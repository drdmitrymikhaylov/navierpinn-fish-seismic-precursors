# Changelog

## 2026-12-04

- The ICC table was eleven point estimates from 39 fish. Fish-level
  bootstrap (2 000), permutation of fish labels (2 000), ICC on ranks and
  leave-one-fish-out for every metric: displacement median 0.28 [0.15, 0.44]
  (48 % of resamples above 0.28), five of eleven intervals reach past 0.28,
  every upper end below 0.5; turn persistence (0.02, p = 0.17) is the one
  ICC not distinguishable from zero. On ranks the heavy-tailed metrics'
  ICCs rise (turn dispersion 0.13 → 0.23; the gain follows the tail ratio,
  Spearman +0.49) and the eight structured metrics sit within 0.21–0.31.
  Per-fish calibration tried on exp2's splits (each fish centred on its
  first-half median, 29 fish, 250 records): 1.81 % vs 2.04 % false alarms,
  power identical — nothing measurable at one recording. **Finding 4
  corrected:** of the 1.53 % delivered by the 99th-percentile rule, 1.33 %
  is what the sample quantile of 296 records delivers on iid data (the
  same-fish other-half check gives 1.69 % against 1.65 % expected); the new
  fish add 0.2 points, about 1.2× not 1.5×. New section "The animal or the
  moment, with intervals"; findings 3 and 4, the ICC paragraph, the frozen-
  detector paragraph and the pooling sentence qualified in place.
  `src/icc_intervals_check.py`, `results/icc_intervals_check.json`,
  `tests/test_icc_intervals.py` (8 tests).

## 2026-10-19

- LICENSE now holds the standard MIT text and LICENSE-CONTENT the standard CC BY 4.0 text, so GitHub recognises the licence (it showed "Other" before). The terms are unchanged; the note on what each licence covers moved to `NOTICE.md`.
- The scan's calibrated threshold (robust z 11.97 vs 3.15 for the single
  metric) was never explained. Re-run of exp2's 200 splits with the arg-max
  kept: turn dispersion owns 57 % of the scan's alarms, median absolute turn
  28 %, seven of the eleven metrics (the primary among them) none. At one
  recording the scan's power equals its false-alarm rate (1.50 %) at every
  shift up to 3 SD — exactly blind, not "nearly". Leave-one-metric-out buys
  at most 0.04 of power; a per-metric calibrated scan needs each metric's
  sample maximum (q = 0.9998) and delivers 3.8 % / 10.9 % false alarms at
  1 / 16 recordings. Minimum detectable effect at 80 %: single 2.8 / 1.9 /
  1.4 / 0.97 SD at 2 / 4 / 8 / 16 recordings, scan 2.0 / 1.35 at 8 / 16.
  New section "Who sets the scan's threshold", finding 8, two sentences in
  "How long a look" qualified ("eleven heavy tails" → two).
  `src/scan_threshold_check.py`, `results/scan_threshold_check.json`,
  `tests/test_scan_threshold.py` (6 tests). Two tracked `._*` files removed.

## 2026-09-23

- The pooled power table was read at "the calibrated 1 % false-alarm rate";
  the zero-effect column of the same sweep says the pooled detector delivers
  1.6 → 4.0 % (single) and 1.5 → 6.7 % (scan) as k goes 1 → 16. New section
  "Where the pooled power table gets it wrong" with the table, the √k / ICC
  arithmetic (between-fish share 0.22 → 0.82 at k = 16) and the corrected
  reading of findings 5 and 6. Bout-level tail table gets 2σ and 4σ columns
  (turn angle: 133× the Gaussian promise at 4σ, one in 119). Observed median
  radius corrected 0.56 → 0.55; "pooled-power sweeps are held privately" was
  wrong (it is in `exp2_detector.py`). Added `src/pooling_check.py`,
  `results/pooling_check.json`, `tests/test_readme_numbers.py` (8 tests).
