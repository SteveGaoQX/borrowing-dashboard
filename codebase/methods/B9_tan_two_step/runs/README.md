# B9 runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its scripts; all share
`common.R`, which loads the chosen `tan_exp_twostep` (code/run_M6_TAN.R, functions only) and `TAN_method`
(code/TAN_method.R). Run on Harvard Cannon, R 4.5.1, survival 3.8.3 (`run_cannon.sh`; R 4.3.3 with survival 3.5.8
gave the same numbers to 1e-15). actual.json has n_checks, n_passed, verdict and `pass` over every criterion of
expected.json.

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | exponential two-step, 20 data sets | Poisson GLM and survreg with the same weights, c = 0 / 1e6 limits; 1e-10 (survreg 1e-8) | passed, 11/11 |
| 2 | Cox two-step (TAN_method), 20 data sets | weighted Cox written in base R; 1e-10 (TAN_method's coxph defaults 1e-7) | passed, 7/7: its SE is the robust one (0.96 of the model-based) |
| 3 | Tan et al. (2022) Section 3, 64 cells × 5,000 | the paper's text and Figures 2a, 2b, 3; 3 MC SE + reading error | reproduced, 195/195: power 0.885 (paper 0.885), maximum type I error 0.098 (0.097) |
