# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdd-sys/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdd-sys/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): read one irregularly sampled vibration series (timestamps in elapsed days, positive amplitudes) and classify its underlying baseline trend — `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` — and, for a change, estimate the onset time.

A single-file Python program (`main.py`, standard library only, no dependencies). It reads one JSON line per `.in` file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line per matching `.out` file to `MAKEFUN_OUTPUT_DIR` (default `/output`).

## Method

1. **Floor separation.** Low readings logged during inactive periods are separated from active readings by the largest multiplicative gap in the sorted log-values, guarded by a ratio test and a time-overlap test so a genuine low plateau of a step is never mistaken for the floor. A lone 1–3 reading "active" group needs a far bigger separation than a substantial one, so a glitch cluster above the baseline is not split off as the active set.
2. **Glitch removal.** Isolated sensor glitches are dropped: a reading far from the local median on both sides while the two sides agree with each other. Steps, spikes and ramps are kept. Glitches still count as active for the insufficient-data rules, per the brief.
3. **Rules A / B.** Fewer than 15 active readings, or an active span under 14 days, is `insufficient_data` — applied on the active set, glitches included.
4. **Forward scan with local validation.** The de-glitched active readings are binned by day (median per day) and smoothed with 5- and 7-bin rolling medians. A candidate is at least 3 of the next 5 short-smoothed bins above the local baseline. Every candidate is validated locally before it is accepted: a genuine change either never drops back to the baseline (a step or a rise) or drops back and stays far below the departure level (a spike); a recurring operating level drops back and its level comes back (or a new level follows, which the scan finds on its own); a restart transient decays at once. The whole series is in view, so "before" and "after" both count — that is what separates a level block from a change.
5. **Shape classification.** The post-change quarters of the smoothed bins decide the label: still rising → `sustained_rise`; flat plateau → `step_stable`; back near baseline after a peak → `spike_recovery`. A departure that exists only in the last 2–5 readings is judged by rule C (the time test on the full active timestamps).
6. **Onset refinement.** For a step or spike, the split between consecutive readings that maximises the local two-sample median difference (upward jumps only). For a rise, the average of a walk-back along the smoothed series and the crossing of a robust line fitted to the early rise with the pre-change baseline.

## Validation

**Provided examples: 8/8 pass** with the house checker (all 8 dev cases, label and onset).

**Synthetic对照 (125 cases per seed, 25 per label, known change points; generator mimics the dev cases — inactive floor, two recurring operating levels, daily/weekly cycles, restart transients, glitches, sparse sampling):**

| seed | sustained_rise | step_stable | spike_recovery | no_change | insufficient_data | total label | onset within checker tolerance |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 22/25 | 18/25 | 21/25 | 19/25 | 19/25 | 99/125 = 79% | 51/75 |
| 2 | 23/25 | 19/25 | 18/25 | 19/25 | 17/25 | 96/125 = 77% | 46/75 |
| 3 | 23/25 | 14/25 | 19/25 | 19/25 | 17/25 | 92/125 = 74% | 47/75 |

Onset error (change cases): mean |err| 5.9–8.5 days, median 2.4–3.4 days across the three seeds. The checker allows 4 days around the bracketing interval.

**Timing / scale:** a 30,000-reading series over 3,650 days runs in ~0.2 s total (limit 1.2 s per case). Edge cases (n = 4, all-floor, constant series) return `insufficient_data` / `no_change` without crashing.

Known weakness: the step-vs-rise split is the hardest distinction — recurring operating levels make a flat plateau's smoothed level wander by up to ~0.1–0.2 dex, which can look like a slow rise, and a slow rise's early bins can look like a plateau. Onset errors are dominated by cases where the true change falls inside a long sampling gap (the onset is then only bracketed by the gap) or by a level block immediately before the true change.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Set `VIB_DEBUG=1` for a per-case trace on stderr (trigger bin, baseline, shape statistics).

## License

MIT — see [LICENSE](LICENSE).
