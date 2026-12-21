# B3 runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its scripts; runs/1
and 2 share `common.R`. psrwe 3.2-2, survival 3.8.3, all run on Harvard Cannon, R 4.5.1 (`3/setup_cannon.sh`).
actual.json has n_checks, n_passed, verdict and `pass` over every criterion of expected.json.

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | one stratum, no borrowing, 20 data sets | survival::survfit / survdiff; 1e-10 | partly passed, 6/7: naive RMST SE 0.8 % too large (integral to the next event time after τ) |
| 2 | the pipeline written again in base R, 10 data sets | psrwe; 1e-10 (overlap 2e-3) | passed, 16/16 |
| 3 | Chen et al. (2024) Tables 4–7, 14 rows × 3,000 (Cannon) | the paper's tables; 3 MC SE | partly reproduced, 128/129: S1N_K5 log-rank jackknife rate 0.054 vs 0.038, over the limit by 0.0009 |
