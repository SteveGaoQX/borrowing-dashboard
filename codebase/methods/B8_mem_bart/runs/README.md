# B8 runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its script; runs/1, 3,
4, 5 share `common.R`. borrowr 0.2.0, BART 2.9.10. All run on Harvard Cannon, R 4.5.1 (runs/1, 3, 4, 5 and the summaries
of runs/2 and 6 by `run_cannon.sh`; R 4.3.3 gave the same numbers to 1e-10). actual.json has n_checks, n_passed, verdict
and `pass` over every criterion of expected.json. MDS-1 has no B8 method (its outcomes are survival; borrowr is
continuous only).

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | package example `?pate`, Bayesian linear model, 3 exch_prob settings | normal-inverse-gamma closed form in run.R; log ML 1e-6, MEM probabilities 1e-7 | passed, 18/18 |
| 2 | paper Figure 1, 33 cells × 1,000 (Cannon) | values read from Figure 1; 3 √(2 MCSE² + reading error²) | passed, 176/176, largest difference 0.056 |
| 3 | stability of the BART MEM probabilities over seeds | SD of P(exchangeable) < 0.05 at nprior 100 | not passed: SD 0.18 (0.11 at nprior 400) |
| 4 | MEM step of pate(BART) rebuilt from bart(), and its two limits | exact | passed, 16/16 |
| 5 | the warning of every BART fit | the same fits with a one-row test set; exact | passed, 15/15; from `src/cwbart.cpp` line 82, no effect |
| 6 | paper Figure 2 (ACIC 2016), 77 scenarios × 50 (Cannon) | box statistics read from Figure 2; 3 √(2 SE² + 0.006²) | passed, 51/51: 50 box statistics, and all 3,850 replicates complete |
