# B1 runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its scripts; runs/1–3
share `common.R`. psrwe 3.2-2, beastt 0.0.3, rstan 2.32.7, all run on Harvard Cannon, R 4.5.1 (`4/run_cannon.slurm`).
actual.json has n_checks, n_passed, verdict and `pass` over every criterion of expected.json.

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | psrwe_powerp, fixed a_s, binary and continuous, A = 0 / 40 / 150 | closed forms; 4 Monte Carlo SEs | partly passed, 30/31: continuous with a_s = 0 in a stratum while A > 0 stops with an error |
| 2 | beastt IPW power prior and robust mixture, binary and normal | closed forms; 1e-7 | passed, 20/20 |
| 3 | beastt's own tests (binary, normal, Weibull vs its Stan reference models) | the package's tolerances | partly passed, 46/56: 8 input checks missing in 0.0.3, 2 MCMC tests with a 2-SE limit |
| 4 | Wang et al. (2019) Tables 1–2, 16 configurations × 3,000 | the paper's tables; 3 MC SE + rounding | partly reproduced, 293/400: Scenario II 186/192; Scenario I intervals too narrow and no-stratification bias too large |
