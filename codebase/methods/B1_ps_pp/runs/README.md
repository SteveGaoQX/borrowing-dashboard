# B1 — proposed validated reproducible runs (task 4)

None exists yet as a saved run. Each run will get `runs/<k>/` with input.json, params.json, seed, expected.json,
actual.json and CHECK.md (codebase/README.md).

| k | Run | Input | Fixed seed / hyperparameters | Trusted reference and tolerance | Status |
|---|---|---|---|---|---|
| 1 | psrwe_powerp binary, fixed a_s, vs conjugate closed form | `examples/datasets/synthetic_pscl_imbalanced_v1` | seed 11; 5 strata, stra_ctl_only TRUE, trim both, A ∈ {0, 40, 150}, distance, 4 chains × 4000 | per-stratum Beta(1 + a_s x0 + x1, 1 + a_s(n0 − x0) + n1 − x1) means and overall weighted mean; |diff| < 4 MCSE; A = 0 must equal the Beta(1,1) current-only posterior | TODO (the A = 40 case already passes inside `smoke_test.R`) |
| 2 | beastt binary IPW power prior + robust mixture vs closed form | same dataset | no randomness; Beta(0.5,0.5), 0.5/0.5 | independent recomputation of the weights (glm), Beta power prior and mixture posterior; abs 1e-10 | TODO (passes inside `smoke_test.R`) |
| 3 | beastt Weibull IPW power prior vs beastt's own Stan reference models | beastt `int_tte_df` / `ex_tte_df` | as in `tests/testthat/test-tte.R` | `tests/testthat/code_for_tte_tests_Stan.R` (independent Stan code, compiled) — tolerances as in the package tests | TODO, **needs Rockfish** (Stan compilation) |
| 4 | three-route comparison (T3): psrwe vs beastt vs psborrow2 (`weight_var` ATT weights) on one binary dataset | `synthetic_pscl_imbalanced_v1` and `_balanced_v1` | fixed seeds; documented settings | not an agreement test: report differences and explain them by construction (strata + budget vs raw IPW vs fixed weights); degenerate checks: zero weights → current-only in all three | TODO, psborrow2 part needs Rockfish (CmdStan) |
| 5 | operating characteristics, binary, both routes | the 5 PSCL scenarios of `examples/oc_demo_pscl` (generator `dynborrow.sim.participants`) | 1000 reps, seeds as in FINDINGS.md | NO_BORROW / FULL_POOL anchors and the PSCL results in `examples/oc_demo_pscl/FINDINGS.md`; type I error and bias with MC SE | TODO |
