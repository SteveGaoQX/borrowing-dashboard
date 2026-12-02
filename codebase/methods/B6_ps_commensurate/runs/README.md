# B6 — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. runs/1–6 assembled (2026-11-23);
MDS-1 has no B6 method.

`pass` in each actual.json covers every rule of its expected.json, with `n_checks`, `n_passed` and `verdict`
(`verdict.py k` for runs/1–3 and 6, `4/summarise.R`, `5/compare.py`). Now: runs/2, 5, 6 passed; runs/1 10/12, runs/3 4/6,
runs/4 38/40 partly passed.

runs/1–3 share one cohort: `cohort.R` regenerates the 450 patients and takes the 50 matched external controls from
`1/matched_external_ids.json`.

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | Aligned cross-check psBayesborrow ↔ psborrow2 (binary, continuous, survival) | the runs/2 data: trial 100 T / 50 C + 50 PS-matched external controls, covariates cov1–cov3 in both | psBayesborrow half-Cauchy(1) on τ_SD, importance-reweighted to psborrow2's Gamma(0.5, b) on τ_prec = 1/τ_SD², b ∈ {0.125, 2}; flat / Normal(0, 1000) elsewhere; 4 chains × 20000 (psBayesborrow), 4 × 15000 (psborrow2) | each other (two independent Stan programs for the same model) | posterior mean / sd of θ within 2 MCSE | **done 2026-11-23**: continuous and survival within 2 MCSE (max z 1.70); binary within 2 MCSE on a repeat with fresh seeds, z 2.05 / 2.36 on the first seeds (psBayesborrow's MCSE understated by its divergences); all means within 0.007, see `1/CHECK.md` |
| 2 | Fences | 200 patients: the smoke-test design (seed 20261019) with a continuous outcome added, trial 100 T / 50 C + 50 PS-matched external controls (`cohort.R`; the same cohort as runs/1 and 3) | `noborrow` and `fullborrow` with flat priors, long chains | `glm(binomial)` MLE on trial-only and pooled data (flat prior → posterior mode = MLE; mean close for n ≈ 200) | ≤ 0.1 MLE-SE | **done 2026-11-23** (binary, continuous, survival; 4 × 5000): all within 0.1 MLE-SE (max 0.055), see `2/CHECK.md` |
| 3 | Degenerate τ | the runs/2 cohort | half-normal scale 1e-3 (τ → 0) and half-Cauchy scale 1e3 | τ → 0: `fullborrow` of the same package; τ → large: the separate-intercept MLE (not `noborrow`: psBayesborrow shares the covariate coefficients across sources) | τ → 0: 2 MCSE; τ → large: 0.1 MLE-SE | **done 2026-11-23**: τ → large passes for continuous / survival, binary 0.106 MLE-SE; τ → 0 unusable (7–31 % divergent draws, n_eff down to 33, continuous 3.7 MC SE from fullborrow: centred parametrisation, no `adapt_delta`), see `3/CHECK.md` |
| 4 | Operating characteristics vs drift | psBayesborrow `trial.simulation.bin` / `.t2e` with `driftOR` / `driftHR` ∈ {1, 1.5, 2}, 500 reps | n.EC = 50, normal 0.5 vs cauchy 2.0; fixed seeds | no published table identified for psBayesborrow; reference = the noborrow / fullborrow fences run on the same replicates (type I error and bias of the commensurate prior are expected to lie between them) | 2 MC SE | **done 2026-11-23** (Cannon, 8 scenarios × 500 reps): commensurate between the fences in 16/16 cells; half-normal(0.5) type I error 0.060 under adverse drift; 2–8 % divergent draws per fit; see `4/CHECK.md` |
| 5 | PS weighting route | psborrow2 `match_weight_02_application` vignette data | as in the vignette | vignette's printed posterior summaries | rounding of the vignette | **done 2026-11-23**: 99/99 printed numbers reproduced to the last digit (CmdStan 2.36.0, seed 123), see `5/CHECK.md` |
| 6 | psborrow2 PS-weighting route on the smoke-test data (binary, survival) | all 450 smoke-test patients; external weight PS/(1−PS) divided by its maximum | borrowing_none / borrowing_full / hierarchical commensurate with Gamma(0.5, 0.125) and Gamma(0.001, 0.001); 4 chains × 5000 | weighted glm / survreg (fences); commensurate between the fences | 0.1 MLE-SE; 2 MCSE | **done 2026-11-23**: fences within 0.044 MLE-SE, both commensurate fits between them, see `6/CHECK.md` |
