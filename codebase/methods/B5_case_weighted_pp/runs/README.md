# B5 runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its scripts; all share
`common.R`, which loads the chosen `cwpp()` (code/cwpp.R) and the authors' data generator. Run on Harvard Cannon,
R 4.5.1, ks 1.15.3, hesim 0.5.8 (`setup_cannon.sh`, `run_cannon.sh`). actual.json has n_checks, n_passed, verdict and
`pass` over every criterion of expected.json.

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | `cwpp(censoring = "authors")`, 12 cases of the authors' design | the authors' 02-full-sims.R as published; weights exact, HRs 1e-12 | passed, 24/24, all differences 0 |
| 2 | censoring model, final fit, rotate3, guard, Box p-value | count / exposure, own Newton-Raphson, the paper's f_p, exact Box p-value; 1e-6 (glm's stop) to 1e-15, Box p 0.02 / 0.06 | partly passed, 46/47: the KDE Box p-value is off by up to 0.078 when the censoring rate jumps at κ, as the authors' count makes it |
| 3 | Kwiatkowski et al. (2024) Section 3, 60 cells × 2,000 | the paper's text and Figures 1–3; 3 MC SE + reading error | partly reproduced, 119/191 with the authors' count (Figure 2 low censoring 28/28), 102/191 with the last-row count |
