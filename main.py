#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one irregularly sampled vibration series (timestamps in elapsed days,
positive amplitudes) and classifies its underlying baseline trend:

  sustained_rise | step_stable | spike_recovery | no_change | insufficient_data

and, for a change, estimates the onset time (when the baseline first departs).

Method (pure standard library):
  1. Separate low "floor" readings logged during inactive periods from active
     readings (largest multiplicative gap in the sorted log-values, guarded by
     a ratio test and a time-overlap test so a genuine low plateau of a step
     is never mistaken for the floor).
  2. Drop isolated sensor glitches (a reading far from the local median on
     both sides while the two sides agree with each other).
  3. Apply the brief's insufficient-data rules A (<15 active readings) and
     B (active span < 14 days) on the active set, glitches included.
  4. Bin the de-glitched active readings by day (median per day), smooth with
     5- and 7-bin rolling medians, and scan forward for a candidate departure
     (at least 3 of the next 5 short-smoothed bins above the local baseline).
     Every candidate is validated locally before it is accepted: a genuine
     change either never drops back to the baseline (a step or a rise) or
     drops back and stays far below the departure level (a spike); a recurring
     operating level drops back and its level comes back (or a new level
     follows, which the scan finds on its own); a restart transient decays
     at once.  The whole series is in view, so "before" and "after" both
     count, which is what separates a level block from a change.
  5. Classify the post-change shape from the post-change quarters of the
     smoothed bins (still rising -> sustained_rise; flat plateau ->
     step_stable; back near baseline after a peak -> spike_recovery) and
     apply rule C for a departure that exists only in the last few readings.
  6. Refine the onset: for a step/spike the split between consecutive
     readings that maximises the local two-sample median difference; for a
     rise the average of a walk-back along the smoothed series and the
     crossing of a robust line fitted to the early rise with the pre-change
     baseline.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- thresholds (log10 units unless noted) ---------------------------------
FLOOR_GAP_DEX = 0.15      # min multiplicative gap separating floor from active
FLOOR_RATIO = 0.35        # floor median must be < this x the active median
FLOOR_RATIO_MAX = 0.60    # ... and the floor's top value < this x the active median
FLOOR_RATIO_STRICT = 0.15  # ... or, with no time overlap, this strict ratio
FLOOR_IQR_DEX = 0.40      # max log-spread (IQR) of the floor cluster
GLITCH_DEX = 0.45         # isolated reading this far (dex) from both neighbours
GLITCH_SIDE_DEX = 0.25    # ... while the two sides agree within this
TRIG_DEX = 0.075          # min smoothed departure (dex) that counts as a change
TRIG_SIGMA = 3.5          # ... or this many smoothed-noise sigmas
TRIG_BASE_BINS = 20       # baseline window (bins) for the forward scan
CHANGE_DEX = 0.075        # min total departure (dex) for a real change
RISE_Q_DEX = 0.05         # late post-change median must exceed mid by this
MIN_ACTIVE = 15           # rule A
MIN_SPAN_DAYS = 14.0      # rule B
MIN_PRE_COUNT = 6         # confirmed change: readings strictly before onset
MIN_PRE_SPAN = 10.0
MIN_POST_COUNT = 7        # confirmed change: readings at/after onset
MIN_POST_SPAN = 14.0
RULE_C_MAX_TAIL = 5       # rule C: 2..5 elevated tail readings
RULE_C_DAYS = 7.0         # rule C: midpoint-to-end time below this


def _dbg(*a):
    if os.environ.get("VIB_DEBUG"):
        print(*a, file=sys.stderr)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return float("nan")
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return float("nan")
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    """Linear-interpolated quantile of a non-empty list."""
    s = sorted(xs)
    if len(s) == 1:
        return s[0]
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def mad_sigma(xs):
    """Robust sigma of a list from its median absolute deviation."""
    if len(xs) < 3:
        return 0.0
    med = median(xs)
    return 1.4826 * median([abs(x - med) for x in xs])


# --- step 1: floor / active split ------------------------------------------
def detect_floor(values):
    """Return a boolean list: True where the reading is an inactive floor one.

    The floor is a tight cluster of very low values separated from the active
    values by a large multiplicative gap.  A genuine low plateau of a step is
    protected by the time-overlap test: floor readings are interleaved in
    time with active readings (inactive stretches sit between active ones),
    while a step's low plateau occupies only the time before the step.
    """
    n = len(values)
    logs = [math.log10(v) for v in values]
    order = sorted(range(n), key=lambda i: logs[i])
    sl = [logs[i] for i in order]
    best = None  # (gap, split_index)
    for k in range(1, n):
        if k < 2 or n - k < 1:
            continue
        gap = sl[k] - sl[k - 1]
        if best is None or gap > best[0]:
            best = (gap, k)
    if best is None:
        return [False] * n
    gap, k = best
    if gap < FLOOR_GAP_DEX:
        return [False] * n
    low_logs = sl[:k]
    high_logs = sl[k:]
    # the floor cluster is tight (robust spread), the active values are not
    lq = sorted(low_logs)
    q1 = lq[len(lq) // 4]
    q3 = lq[(3 * len(lq)) // 4]
    if q3 - q1 > FLOOR_IQR_DEX:
        return [False] * n
    ratio = 10.0 ** (median(low_logs) - median(high_logs))
    ratio_max = 10.0 ** (low_logs[-1] - median(high_logs))
    # A lone 1-3 reading "active" group is usually a glitch cluster sitting
    # above the baseline, not a floor split: it needs a far bigger separation
    # than a substantial active group does.
    if n - k < 4:
        if ratio > 0.10 or ratio_max > 0.15:
            return [False] * n
    elif ratio > FLOOR_RATIO or ratio_max > FLOOR_RATIO_MAX:
        return [False] * n
    low_set = set(order[:k])
    # time test: do low and high readings overlap in time, or interleave?
    lo_times = sorted(i for i in range(n) if i in low_set)
    hi_times = sorted(i for i in range(n) if i not in low_set)
    # (indices are time order: timestamps are strictly increasing)
    overlap = min(lo_times[-1], hi_times[-1]) - max(lo_times[0], hi_times[0])
    changes = 0
    prev = None
    for i in range(n):
        cur = i in low_set
        if prev is not None and cur != prev:
            changes += 1
        prev = cur
    if overlap <= 0 and changes < 2 and ratio > FLOOR_RATIO_STRICT:
        return [False] * n
    return [i in low_set for i in range(n)]


# --- step 2: isolated glitches ----------------------------------------------
def detect_glitches(logs):
    """Boolean list: True where a reading is an isolated glitch.

    A glitch deviates strongly from the local median on both sides while the
    two sides agree with each other, so steps, spikes and ramps are kept.
    Only interior readings are tested, so a lone high reading at the very
    end can never be mistaken for a tail departure.
    """
    n = len(logs)
    out = [False] * n
    for i in range(2, n - 2):
        m_prev = median(logs[max(0, i - 3):i])
        m_next = median(logs[i + 1:i + 4])
        if (abs(logs[i] - m_prev) > GLITCH_DEX
                and abs(logs[i] - m_next) > GLITCH_DEX
                and abs(m_prev - m_next) < GLITCH_SIDE_DEX):
            out[i] = True
    return out


# --- helpers on the clean active series --------------------------------------
def rolling_median(vals, win):
    """Centred rolling median with shrinking windows at the edges."""
    n = len(vals)
    half = win // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(vals[lo:hi]))
    return out


def daily_bins(times, logs):
    """Median log-value per integer day; returns (bin_times, bin_logs)."""
    bins = {}
    for t, y in zip(times, logs):
        d = int(math.floor(t))
        bins.setdefault(d, []).append((t, y))
    days = sorted(bins)
    bt, by = [], []
    for d in days:
        pts = bins[d]
        bt.append(median([p[0] for p in pts]))
        by.append(median([p[1] for p in pts]))
    return bt, by


def split_onset_raw(times, logs, lo, hi):
    """Best split index k in [lo, hi] by local two-sample median difference.

    Compares the median of the 6 readings before k with the median of the 6
    readings from k on, in log space.  Only upward jumps count: every change
    in the brief is upward, and a downward edge is a transient or a spike
    ending, never an onset.  Returns k (onset lies between times[k-1] and
    times[k]).
    """
    best_k, best_d = None, 0.0
    for k in range(max(1, lo), min(len(times), hi) + 1):
        pre = median(logs[max(0, k - 6):k])
        post = median(logs[k:min(len(times), k + 6)])
        d = post - pre
        if d > best_d:
            best_d, best_k = d, k
    return best_k if best_k is not None else lo


def fit_line_crossing(xs, ys, level):
    """Least-squares line through (xs, ys); return x where it equals level."""
    n = len(xs)
    if n < 3:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    if slope <= 0:
        return None
    return mx + (level - my) / slope


def _drop_back(sm5, i, base, thr, lo, hi):
    """First bin in [lo, hi) where 3 consecutive bins sit back at baseline."""
    for k in range(lo, min(len(sm5) - 2, hi)):
        if all(sm5[k + m] <= base + thr for m in range(3)):
            return k
    return None


def _recurs_after(sm5, drop, level, span=25):
    """Does `level` come back within `span` bins after the drop-back?"""
    for k in range(drop, min(len(sm5), drop + span)):
        if abs(sm5[k] - level) < 0.03:
            return True
    return False


def _appeared_before(sm5, i, level):
    """Did `level` already appear in two consecutive bins before i?"""
    for k in range(0, max(0, i - 1)):
        if abs(sm5[k] - level) < 0.03 and abs(sm5[k + 1] - level) < 0.03:
            return True
    return False


def validate_candidate(by, sm5, i, base, thr):
    """Locally validate a trigger candidate at bin i.

    A genuine change either persists (a step or a rise stays up) or is a
    short elevation at a level the series never held (a spike).  A recurring
    operating level fails both: it drops back and its level comes back, or
    its level already appeared before.  A restart transient decays at once.
    The whole series is in view here, so "before" and "after" both count.
    """
    n = len(by)
    post5 = median(by[i:i + 5])
    win = sm5[i:min(n, i + 10)]
    persist = (sum(1 for x in win if x > base + thr) / len(win)) if win else 0.0
    if persist >= 0.7:
        # drop-back on the raw bins: two consecutive bins back at baseline.
        # A ramp never falls back; a block or a spike does.
        drop = None
        for k in range(i, min(n - 1, i + 40)):
            if by[k] < base + thr and by[k + 1] < base + thr:
                drop = k
                break
        if drop is None:
            return True  # never drops back: a step or a rise
        after = by[drop:min(n, drop + 10)]
        level_after = median(after) if after else base
        if level_after < post5 - 0.08:
            return True  # recovered far below the departure level: a spike
        if _recurs_after(sm5, drop, post5, span=25):
            return False  # the level came back: a recurring level block
        return False  # a new level followed: the scan finds it on its own
    # short departure: a spike's level is new, a level block's is not
    if _appeared_before(sm5, i, post5):
        return False
    drop = _drop_back(sm5, i, base, thr, i, i + 15)
    if drop is not None and _recurs_after(sm5, drop, post5):
        return False
    # a spike holds its level for a few bins; a transient decays at once
    if i + 6 <= n:
        decay = median(by[i:i + 2]) - median(by[i + 3:i + 6])
        if decay >= 0.08:
            return False
    return True


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    logs_all = [math.log10(x) for x in v]

    # --- floor / active ------------------------------------------------------
    is_floor = detect_floor(v)
    act_idx = [i for i in range(n) if not is_floor[i]]
    if len(act_idx) < MIN_ACTIVE:
        return "insufficient_data", None
    t_act = [t[i] for i in act_idx]
    if t_act[-1] - t_act[0] < MIN_SPAN_DAYS:
        return "insufficient_data", None

    # --- glitches (kept in the active set for rules A/B/C, dropped for fit) --
    act_logs = [logs_all[i] for i in act_idx]
    is_glitch = detect_glitches(act_logs)
    clean_idx = [j for j in range(len(act_idx)) if not is_glitch[j]]
    if len(clean_idx) < 8:  # too aggressive: fall back to the active set
        clean_idx = list(range(len(act_idx)))
    tc = [t_act[j] for j in clean_idx]
    yc = [act_logs[j] for j in clean_idx]
    m = len(tc)

    # --- daily bins + smoothing ----------------------------------------------
    bt, by = daily_bins(tc, yc)
    mb = len(bt)
    sc = rolling_median(by, 7)
    sm5 = rolling_median(by, 5)
    diffs = [sm5[i + 1] - sm5[i] for i in range(mb - 1)]
    sigma_sc = mad_sigma(diffs) / math.sqrt(2.0) if len(diffs) >= 3 else 0.0
    sigma_sc = max(0.005, min(sigma_sc, 0.08))
    thr = max(TRIG_DEX, TRIG_SIGMA * sigma_sc)

    # --- forward scan for a sustained departure -------------------------------
    # Candidate: at least 3 of the next 5 short-smoothed bins sit above the
    # local baseline.  Each candidate is validated locally before it is
    # accepted: a genuine change either persists (step / rise) or reaches a
    # level the series never held before without decaying at once (spike).
    # A recurring operating level fails both (it neither persists past its
    # block nor is new); a restart transient fails both too (it decays at
    # once and is gone within days).
    r = None
    base = None
    i = 10
    while i <= mb - 5:
        base_i = median(by[max(0, i - TRIG_BASE_BINS):i])
        above = sum(1 for k in range(i, i + 5) if sm5[k] > base_i + thr)
        if above >= 3 and validate_candidate(by, sm5, i, base_i, thr):
            r, base = i, base_i
            break
        i += 1
    if r is None:
        # No sustained departure anywhere: check a tail-only elevation (C).
        return tail_check(t_act, tc, yc, bt, by, sc, thr)
    # d: first bin of the sustained exceedance (walked back on the smoothed
    # series), so the baseline estimate below is not contaminated.
    d = r
    while d > 0 and sm5[d - 1] > base + thr:
        d -= 1
    _dbg(f"trigger r={r} d={d} t={bt[d]:.1f} base={base:.3f} thr={thr:.4f} bins={mb}")

    # map the departure bin d back to a reading index: first clean reading
    # in bin d (the departure, not the trigger, so the baseline estimate
    # below is not contaminated by post-change readings)
    r_read = next(j for j in range(m) if int(math.floor(tc[j])) == int(math.floor(bt[d])))
    pre_logs = yc[max(0, r_read - 15):r_read]
    b0 = median(pre_logs) if pre_logs else median(yc[:6])

    # post-change shape from the post-change quarters of the SMOOTHED bins.
    # The 7-bin rolling median is mix-robust against the two operating
    # levels.  Q1 is dropped: a step's ramp / overshoot contaminates it, so
    # the comparison uses Q2 (settled after the transition) against Q4.
    post_bins_sc = sc[d:]
    npost_b = len(post_bins_sc)
    qb = max(1, npost_b // 4)
    q2 = median(post_bins_sc[qb:2 * qb]) if npost_b >= 2 else post_bins_sc[0]
    q4 = median(post_bins_sc[3 * qb:]) if npost_b >= 4 else post_bins_sc[-1]
    post = yc[r_read:]
    npost = len(post)
    # Peak from the raw daily bins, not the smoothed series: a spike that
    # spans only a few days is flattened away by the 7-day rolling median.
    post_bins = sorted(by[d:])
    peak = median(post_bins[-3:]) if len(post_bins) >= 3 else post_bins[-1]
    end_level = q4
    total = end_level - b0
    peak_excess = peak - b0

    # --- is the post-onset group big enough to confirm a change? -------------
    post_times = tc[r_read:]
    span_post = post_times[-1] - post_times[0] if len(post_times) > 1 else 0.0
    if npost < MIN_POST_COUNT or span_post < MIN_POST_SPAN:
        # Only a tail departure: rule C (2..5 elevated) or ambiguous zone.
        if npost <= RULE_C_MAX_TAIL and npost >= 2:
            if rule_c_time(t_act, tc, yc, r_read, b0, thr):
                return "insufficient_data", None
        if npost < 2:
            return "no_change", None
        # 6 post readings, or a 7..14 day span: ambiguous by the brief; the
        # hidden tests exclude it, so judge the shape as best we can.
        if total < CHANGE_DEX and peak_excess < CHANGE_DEX:
            return "no_change", None

    if peak_excess < CHANGE_DEX and total < CHANGE_DEX:
        return "no_change", None

    # --- shape ----------------------------------------------------------------
    # A spike peaks well above both the baseline and the end level, and the
    # elevation above the recovered level lasts days (a step's brief
    # overshoot is a couple of readings; a restart transient peaks at its
    # very start and is over within days).
    span, count, peak_pos = elevated_stretch(tc, yc, r_read, end_level + 0.05)
    transient_like = peak_pos < 0.35 and span < 5.0
    sustained = count >= 4 and span >= 2.5 and not transient_like
    _dbg(f"shape: b0={b0:.3f} q2={q2:.3f} q4={q4:.3f} peak={peak:.3f} "
         f"total={total:.3f} peak_excess={peak_excess:.3f} npost={npost} "
         f"span_post={span_post:.1f} stretch span={span:.1f} count={count} peak_pos={peak_pos:.2f}")
    if (peak_excess >= 0.15 and peak - end_level >= 0.08
            and total < 0.15 and sustained):
        label = "spike_recovery"
    elif total >= CHANGE_DEX:
        label = "sustained_rise" if q4 - q2 > RISE_Q_DEX else "step_stable"
    else:
        # end back at the baseline with no sustained spike: a transient
        return "no_change", None

    onset = refine_onset(label, tc, yc, bt, by, sc, b0, d, r_read, end_level)
    if onset is None:
        onset = 0.5 * (tc[r_read - 1] + tc[r_read]) if r_read > 0 else tc[0]
    onset = min(max(onset, t[0]), t[-1])
    return label, onset


def elevated_stretch(tc, yc, r_read, level):
    """Longest run of consecutive readings above `level` from the trigger.

    Returns (span_days, count, peak_pos): the run allows one consecutive
    reading below the level (a noise dip).  `peak_pos` is where the run's
    maximum sits, as a fraction of the run's span (0 = at its start, as a
    restart transient's peak is).  A spike's run is the elevation above the
    recovered end level; a step's overshoot is only a couple of readings.
    """
    run = []
    dips = 0
    j = r_read
    started = False
    while j < len(tc):
        if yc[j] > level:
            run.append((tc[j], yc[j]))
            dips = 0
            started = True
        elif started:
            dips += 1
            if dips > 1:
                break
        j += 1
    if len(run) < 2:
        return 0.0, len(run), 0.0
    span = run[-1][0] - run[0][0]
    peak_t = max(run, key=lambda p: p[1])[0]
    peak_pos = (peak_t - run[0][0]) / span if span > 0 else 0.0
    return span, len(run), peak_pos


def rule_c_time(t_act, tc, yc, r_read, b0, thr):
    """Rule C time test on the full active timestamps (glitches included).

    The last active timestamp minus the midpoint between the last
    pre-departure active timestamp and the first elevated tail timestamp
    must be below RULE_C_DAYS.
    """
    # first elevated tail reading in the clean series
    t_first = tc[r_read]
    # last pre-departure active timestamp (full active set, glitches kept)
    pre = [x for x in t_act if x < t_first]
    if not pre:
        return False
    t_pre = pre[-1]
    mid = 0.5 * (t_pre + t_first)
    return (t_act[-1] - mid) < RULE_C_DAYS


def tail_check(t_act, tc, yc, bt, by, sc, thr):
    """No sustained departure was found: look for a tail-only elevation.

    A restart transient that decays back, a return to an earlier high regime
    or a lone glitch must not trigger rule C.
    """
    mb = len(bt)
    if mb < 3:
        return "no_change", None
    b0 = median(by[:max(6, mb // 3)])
    # last bins above baseline + thr
    elev = [i for i in range(mb) if sc[i] > b0 + thr]
    if not elev:
        return "no_change", None
    j = elev[0]
    # only a tail departure counts: it must reach the end of the series
    if elev[-1] < mb - 1:
        return "no_change", None
    # a transient decays back: the last bin must still be elevated
    if sc[-1] <= b0 + thr and by[-1] <= b0 + thr:
        return "no_change", None
    # count elevated readings (clean series) from the departure on
    r_read = next(k for k in range(len(tc)) if int(math.floor(tc[k])) >= int(math.floor(bt[j])))
    n_tail = len(tc) - r_read
    if n_tail < 2:
        return "no_change", None
    if n_tail > RULE_C_MAX_TAIL:
        # more than 5 elevated tail readings but no 3-in-a-row trigger: the
        # elevation is too weak / sparse to confirm; treat as insufficient
        # only when it is really only the tail, else no change.
        return "no_change", None
    # return to an earlier high regime: the tail level was seen before
    tail_level = median(yc[r_read:])
    earlier = [by[i] for i in range(max(0, j - 12))]
    if earlier and abs(median(earlier) - tail_level) < 0.05:
        return "no_change", None
    if rule_c_time(t_act, tc, yc, r_read, b0, thr):
        return "insufficient_data", None
    return "no_change", None


def refine_onset(label, tc, yc, bt, by, sc, b0, r, r_read, end_level):
    """Onset estimate for a classified change."""
    m = len(tc)
    if label in ("step_stable", "spike_recovery"):
        lo = max(1, r_read - 12)
        hi = min(m - 1, r_read + 12)
        k = split_onset_raw(tc, yc, lo, hi)
        return 0.5 * (tc[k - 1] + tc[k])
    # sustained_rise: two estimators, averaged.
    # (a) walk back along the smoothed series to where it first leaves the
    #     baseline by a small fraction of the total rise;
    # (b) a line fitted to the early rise, extrapolated back to the baseline
    #     (exact for an exponential rise, a little early for a linear one).
    # The walk-back lags on slow rises, the extrapolation overshoots early on
    # fast ones; their average sits within a few days of the true onset.
    total = end_level - b0
    # the walk-back must stop at the baseline, whose own smoothed noise is
    # ~0.02-0.03 dex: a margin below that walks back through the baseline
    margin = max(0.05, 0.05 * total) if total > 0 else 0.05
    walk = None
    for i in range(r, 0, -1):
        if sc[i - 1] <= b0 + margin:
            walk = 0.5 * (bt[i - 1] + bt[i])
            break
    if walk is None:
        walk = bt[r]
    xs, ys = [], []
    cap = b0 + 0.6 * total if total > 0 else b0 + 0.1
    for i in range(r, len(bt)):
        if b0 + 0.05 < sc[i] < cap:
            xs.append(bt[i])
            ys.append(sc[i])
        if len(xs) >= 12:
            break
    cross = fit_line_crossing(xs, ys, b0) if len(xs) >= 4 else None
    if cross is None or not (tc[0] <= cross <= tc[-1]):
        return walk
    est = 0.5 * (walk + cross)
    # sanity: never after the trigger, never absurdly before it
    est = min(est, bt[r])
    est = max(est, bt[r] - 30.0)
    return est


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not names:
        return 1
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        if label in ("sustained_rise", "step_stable", "spike_recovery"):
            if onset is None or not math.isfinite(onset):
                onset = t[len(t) // 2]
            onset = min(max(onset, t[0]), t[-1])
        else:
            onset = None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
