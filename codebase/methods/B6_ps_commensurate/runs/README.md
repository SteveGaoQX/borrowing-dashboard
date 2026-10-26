# B6 — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. None assembled yet;
MDS-1 has no B6 method.

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | Aligned cross-check psBayesborrow ↔ psborrow2 (binary) | one trial (100 T / 50 C) + 50 already-selected external controls, intercept-only or identical covariates, no PS step (weights = 1) | psBayesborrow `normal` with scale s on τ_SD; psborrow2 `borrowing_hierarchical_commensurate` with the prior on τ_prec implied by τ_prec = 1/τ_SD² (derive and state the transformed density, or place both on a common grid via importance reweighting); matched flat/vague priors elsewhere; 4 chains × 5000 | each other (two independent Stan programs for the same model) | posterior mean / sd of θ within 2 MCSE | TODO — psborrow2 on Rockfish |
| 2 | Fences | smoke-test data | `noborrow` and `fullborrow` with flat priors, long chains | `glm(binomial)` MLE on trial-only and pooled data (flat prior → posterior mode = MLE; mean close for n ≈ 200) | ≤ 0.1 MLE-SE | partially exists in `smoke_test.R` (one seed, 2 × 600: 0.06 / 0.03 MLE-SE); TODO formal run |
| 3 | Degenerate τ | smoke-test data | half-normal scale 1e-3 (τ → 0) and half-Cauchy scale 1e3 | `fullborrow` and `noborrow` posteriors of the same package | within 2 MCSE | TODO |
| 4 | Operating characteristics vs drift | psBayesborrow `trial.simulation.bin` / `.t2e` with `driftOR` / `driftHR` ∈ {1, 1.5, 2}, 500 reps | n.EC = 50, normal 0.5 vs cauchy 2.0; fixed seeds | no published table identified for psBayesborrow; reference = the noborrow / fullborrow fences run on the same replicates (type I error and bias of the commensurate prior are expected to lie between them) | MC error | TODO (Rockfish array) |
| 5 | PS weighting route | psborrow2 `match_weight_02_application` vignette data | as in the vignette | vignette's printed posterior summaries | rounding of the vignette | TODO — Rockfish |
