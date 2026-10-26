# A1 — proposed validated reproducible runs

Each run will live in `runs/<k>/` (input.json, params.json, seed, expected.json, actual.json, CHECK.md). Binary data
use the engine dataset schema (see `engines/tests/testthat/helper-load.R`).

| # | Input | Fixed settings | Trusted reference | Tolerance | State |
|---|---|---|---|---|---|
| 1 | two historical studies 30/100, 20/80; current control 9/30, treatment 30/60 | a0 = 0.5, also a0 = 0, 1 and c(1, 0); Beta(1,1); seed 1, 20000 draws | closed form Beta(a + Σa0·x, b + Σa0·(n − x)) | 1e-12 | **exists:** `engines/tests/testthat/test-pp-fixed-analytic.R` |
| 2 | same as 1 | a0 = 0.5 | second implementation: BayesPPD 1.1.3 `two.grp.fixed.a0` | 1e-10 | **exists:** `engines/tests/testthat/test-package-engines.R` ("BayesPPD fixed-a0 engine matches the closed form exactly") |
| 3 | smoke example: 20/80 → 13/30, treatment 18/30 | a0 ∈ {0, .25, .5, .75, 1}; Beta(1,1) | closed form + BayesPPD + StudyPrior `binom.PP.FIX` (three implementations) | 1e-10 | TODO (a0 = 0.5 already in `smoke_test.R`) |
| 4 | T2 configuration C8: logistic intercept-only and Poisson log-link, same data, a0 ∈ {0, .25, .5, .75, 1} | matched N(0, 10²) initial prior in all three; seed fixed; 4 × 2500 draws | hdbayes `glm.pp` vs BayesPPD `glm.fixed.a0` vs psborrow2 `borrowing_fixed_power_prior` | within 3 MCSE | TODO (Rockfish; CmdStan) |
| 5 | T3-7: psborrow2 logistic, external flag + weight column | a0 = 0.5 | psborrow2 `borrowing_full` + weights (vignette 6 route) vs `borrowing_fixed_power_prior` | identical within MCSE | TODO (Rockfish) |

MDS-1 (`stat_ai/master_dataset`): no reference run for A1. Its M4_PIP method is a prior-predictive *mixture* prior
(Egidi et al. 2022), not a power prior; its informative component Beta(1 + r_h, 1 + n_h − r_h) equals the A1 prior at
a0 = 1, so MDS-1 counts (`mds1_counts.csv`) can serve as an input for run 3-type checks but carry no A1 expected values.
