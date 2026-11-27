# B2 PSCL — validated reproducible runs (task 4)

All five runs are assembled as `runs/<k>/` folders (2026-11-26, Sijia): input.json, params.json, seed.txt,
expected.json, actual.json, CHECK.md and a script (`run.R`, or `check.py` for runs/4). runs/1, 2, 3, 5 share
`common.R`, which sources the engine files. The same checks also run in the engines test suite
(`engines/tests/testthat/test-pscl.R`, `test-continuous.R`; re-run 2026-11-26 with psrwe 3.2.2: all pass).

| k | Run | Input | Fixed seed / hyperparameters | Trusted reference and tolerance | Status |
|---|---|---|---|---|---|
| 1 | psrwe adapter vs independent base-R oracle | `examples/datasets/synthetic_pscl_{balanced,imbalanced,imbalanced_drift}_v1` | seed 7; 5 strata; allocation ∈ {distance, inverse_distance}; A ∈ {0, 40, 150}; jk; Wald 0.95 | `pscl_reference()` (`engines/R/17_reference_pscl.R`, no psrwe code) with psrwe's overlaps plugged in: estimates, SEs, Wald limits, A_s, λ_s, trimmed count abs 1e-12; overlaps by independent kernel-density integration within 1e-3 | **runs/1, passed 2026-11-26**: max difference 1.1e-16 (18 configurations); overlap 7.6e-4 |
| 2 | Degenerate: A = 0 is the post-stratified current-only analysis | `synthetic_pscl_imbalanced_v1` | A = 0 | closed form: crude rates by stratum, binomial Wald SEs (abs 1e-14); result unchanged when every external outcome is flipped | **runs/2, passed 2026-11-26**: difference 0 |
| 3 | Degenerate: one stratum = pooled composite likelihood over the retained external controls | `synthetic_pscl_imbalanced_v1` | n_strata = 1 | closed form (n_1 ȳ_1 + A ȳ_0) / (n_1 + A), abs 1e-14 | **runs/3, passed 2026-11-26**: difference 0 |
| 4 | Operating characteristics | 5 scenarios × null/alternative, generator `dynborrow.sim.participants` | 1000 reps; seeds and settings in `examples/oc_demo_pscl/*.spec.json`; A ∈ {0, 25, 50, 100} | known truth (quadrature) for bias / coverage; NO_BORROW and FULL_POOL anchors; MC SE ≈ 0.006 at 0.03 | **runs/4, passed 2026-11-26**: 24 no-drift cells, bias within 3 MC SE (max \|z\| 1.79); drift cells reported (from `examples/oc_demo_pscl`, reproduce with `scripts/run_oc_pscl.py 1000 11 8`) |
| 5 | Continuous endpoint vs an independent implementation | `examples/datasets/synthetic_pscl_continuous_imbalanced_v1` (identity-link outcome, residual SD 6, external covariates shifted 0.5 SD) | seed 11; 5 strata; allocation ∈ {distance, inverse_distance}; A ∈ {0, 40, 150}; jk; Wald 0.95 | `pscl_reference(outcome_type = "continuous")` with psrwe's overlaps plugged in: estimates, SEs, Wald limits, A_s, λ_s abs 1e-12; A = 0 by hand (post-stratified means, sd / sqrt(n) SEs) | **runs/5, passed 2026-11-26**: max difference 7.1e-15; A = 0 by hand 1.1e-16 |
