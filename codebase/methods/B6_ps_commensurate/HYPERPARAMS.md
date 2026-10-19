# B6 — PS-adjusted commensurate prior: hyperparameters

DRAFT — not yet reviewed

Chosen implementation on this Mac: psBayesborrow 1.1.0 (`psmatch()` then `commensurate.bin/.cont/.t2e()`).
Rockfish route: psborrow2 0.0.5.1 — its knobs are listed at the end for the cross-check.

## psBayesborrow

| hyperparameter | function | meaning | default | how to choose | when to change |
|---|---|---|---|---|---|
| PS formula | `psmatch(formula = study ~ …)` | covariates in the trial-membership model | — (required) | prognostic covariates and confounders of source membership | always study-specific |
| `n.EC` | `psmatch` | number of external controls kept | — (required) | design: how many external controls to add (e.g. to reach the target control-arm size); must be < pool size | when the pool or the target changes |
| `method.psest`, `method.pslink` | `psmatch` | PS model: glm / gam / gbm / lasso / rpart; link | `"glm"`, `"logit"` | glm unless overlap diagnostics are poor | nonlinear selection |
| `method.whomatch` | `psmatch` | who is matched to the external pool: `conc.contl`, `conc.treat`, `conc.all`, `treat2contl` | — (required) | `conc.treat` (package examples) makes external controls resemble the treated; `conc.contl` resembles concurrent controls | estimand choice (ATT-like vs control-like) |
| `method.matching` | `psmatch` | optimal / nearest / med.* / km.* / cm.* / boot.* | — (required) | optimal (needs optmatch) | large pools (nearest is faster) |
| `method.psorder` | `psmatch` | order for nearest matching | — | `NULL` for optimal | required for nearest |
| `n.boot` | `psmatch` | bootstrap samples for boot.* matching | 100 | — | boot.* only |
| outcome formula | `commensurate.*` | covariates in the outcome model (β shared across sources) | — | same covariates as the PS model, or a prognostic subset | — |
| `method.borrow` | `commensurate.*` | list of priors: `noborrow`, `fullborrow`, `normal` (half-normal on τ, SD scale `scale`), `cauchy` (half-Cauchy, `scale`) | — (required) | include the two fences plus one calibrated commensurate prior; choose `scale` by simulating type I error over a drift range | small concurrent arm (prior dominates) |
| `scale` | inside `method.borrow` | scale of the half-normal / half-Cauchy prior on τ (τ is an SD) | — (package examples: normal 0.5, cauchy 2.0) | smaller scale → τ near 0 → more borrowing | after calibration |
| `chains`, `iter`, `warmup`, `thin` | `commensurate.*` | MCMC | 2, 4000, iter/2, 1 | defaults or longer; check R-hat / divergences on `stan.obj` | divergences (smoke-scale runs had them) |
| `alternative` | `commensurate.*` | direction of the test: `"greater"` (log-OR/mean diff > 0) or `"less"` (log-HR < 0 = benefit) | `"greater"` | match the endpoint: survival benefit is `"less"` | — |
| `sig.level` | `commensurate.*` | reject if P(θ in direction) > 1 − sig.level; CrI = quantiles (sig.level, 1 − sig.level) | 0.025 | protocol α | — |
| `seed` | `commensurate.*` | Stan seed | random | fix for reproducibility | always fix |

Fixed inside the package (not tunable): improper flat priors on θ, γ_EC, γ_CC (except the commensurate link), β and
the Weibull shape; commensurate link only on the intercept.

## psborrow2 (Rockfish), for the cross-check

`create_analysis_obj(data_matrix = create_data_matrix(…, weight_var = "w"), outcome = outcome_*(…, baseline_prior,
…), borrowing = borrowing_hierarchical_commensurate(ext_flag_col, tau_prior), treatment = treatment_details(…))`
then `mcmc_sample(…)`. Knobs: `tau_prior` (prior on τ as a **precision**: gamma, half-normal, …), `baseline_prior`
(prior on the external baseline), `trt_prior`, covariate priors, weights column, CmdStan chains / iterations.

## Settings used in `smoke_test.R` (2026-10-19)

- Data: seed 20261019; trial 100 treated + 50 controls; external pool 300 (cov1 mean 0.4 vs 0, cov2 prevalence 0.55 vs
  0.40, cov3 N(0, 1)); binary logit −1 + 0.5·cov1 + 0.5·cov2 − 0.3·cov3 + log(1.8)·treat; survival log-hazard
  −3 + 0.3·cov1 + 0.3·cov2 − 0.2·cov3 + log(0.7)·treat, censoring U(12, 36).
- `psmatch(study ~ cov1 + cov2 + cov3, n.EC = 50, method.whomatch = "conc.treat", method.matching = "optimal",
  method.psorder = NULL)`.
- `commensurate.bin(y ~ cov1 + cov2 + cov3, method.borrow = list(noborrow, fullborrow, normal 0.5, cauchy 2.0),
  chains = 2, iter = 600, alternative = "greater", sig.level = 0.025, seed = 101)`.
- `commensurate.t2e(Surv(time, status) ~ cov1 + cov2 + cov3, method.borrow = list(noborrow, normal 0.5), chains = 2,
  iter = 600, alternative = "less", seed = 102)`.
- Results: binary posterior mean log-OR noborrow 0.346, fullborrow 0.655, normal0.5 0.542, cauchy2 0.386 (truth 0.588);
  survival log-HR noborrow −0.592, normal0.5 −0.547 (truth −0.357; Cox on trial only −0.608).
