# B10 — srEC / conformal selective borrowing: method metadata

DRAFT — not yet reviewed

## What it does

Goal: estimate the average treatment effect in the trial population, using external controls (ECs) only when, and
only for those patients for whom, they look comparable — and never doing worse than the trial alone.

**srEC (continuous; Gao et al. 2025, Biometrika).**
1. Trial-only doubly robust estimator: AIPW with an outcome model (caret learner) and a treatment propensity score.
2. Augmented calibration weighting (ACW) with all ECs: calibration weights make the ECs' covariate distribution
   match the trial's; efficient if ECs are comparable, biased if not.
3. For each EC, a bias contrast (EC outcome vs the trial-based outcome model) is estimated; an adaptive lasso with
   penalty weights 1/|bias|^ν shrinks small biases to exactly zero. ν ∈ {1, 2} and λ are chosen by minimising an
   estimated MSE (bias² + variance).
4. Final estimator: ACW using only the selected ECs (bias = 0), with an influence-function-based SE. We use the SE of
   the paper's Eq. (4) (`eq4_se/srec_eq4.R`); the package leaves out one term of it and its SE is too small (runs/5).

**srEC_Surv (survival; Gao et al., ICML 2025).** The same idea for survival curves: AIPCW estimators of S1(t), S0(t)
with Cox nuisance models for event and censoring times, trial-membership odds q(X), per-EC bias terms summarised as
RMST at the largest grid time, adaptive lasso selection, and the RMST difference over `k_grid`. No proportional-hazards
assumption on the treatment effect. No SE in the output (the paper bootstraps).

**Conformal selective borrowing (Zhu, Yang, Wang 2025; intFRT).** ECs are selected by conformal p-values against a
trial-fitted model (threshold γ), then an AIPW-type estimator is used; inference by Fisher randomization tests,
which keep type I error control from the trial's randomization.

## When to use it

- Randomized trial (possibly small control arm) plus ECs with patient-level covariates; worry that part of the EC
  population is non-comparable (unmeasured confounding, different care), i.e. contamination at the patient level.
- When a frequentist estimand (ATE / RMST difference) with a "no worse than trial-only" guarantee is wanted.
- Continuous outcomes (srEC), survival without PH (srEC_Surv), binary or continuous with FRT (intFRT).

## Edge cases and failure modes

- **Outcome drift the covariates cannot explain** is what the per-EC bias terms detect; if the whole EC cohort is
  shifted, all ECs are dropped and the estimator falls back to the trial-only AIPW (the protective property).
  Small, diffuse bias is borrowed. Whether the selection separates biased from unbiased ECs depends on sample size and
  bias size: in the single smoke data set (30 % of ECs biased) the kept and rejected ECs had similar bias shares — a
  replicated study is needed before relying on the selection itself.
- **Selection is post hoc**: the reported SE (continuous) does not account for selection in finite samples; FRT
  (intFRT) is the route to exact type I error control.
- **Survival code specifics (srEC_Surv 2.0):** no SE (bootstrap needed — about 25–36 s per fit on MDS-1 sizes, so
  B = 50 is costly); nuisance learners fixed to glm / Cox; the lasso response carries a deterministic +h/2 offset from
  `RMST.surv` (documented in `run_M8_srEC.R`); `k_grid` spacing therefore affects selection; roxygen and code disagree
  on which `X.pred.*` is the event model (the code uses `X.pred.f`).
- **Positivity / overlap:** calibration weights explode when EC covariates fall outside the trial's support
  (`prob.R` is capped to [0.01, 0.99] in srEC_Surv).
- **Learner choice (continuous):** `method` is any caret model; default `"gbm"` in v0.5 / `srEC` 2.0 with 10-fold CV
  is slow; the smoke test uses `"glm"`.
- **Endpoints:** no count; binary estimand not defined in the srEC papers (intFRT has binary code).
- **Output is frequentist** (estimates, SE / CI, selected set; FRT p-values for intFRT).

## References

- Gao C, Yang S, Shan M, Ye W, Lipkovich I, Faries D (2025). Improving randomized controlled trial analysis via
  data-adaptive borrowing. *Biometrika* 112(2):asae069.
- Gao C, Yang S, Shan M, Ye W, Lipkovich I, Faries D (2025). Doubly protected estimation for survival outcomes utilizing
  external controls for randomized clinical trials. ICML 2025 (PMLR 267); arXiv 2410.18409.
- Zhu K, Yang S, Wang X (2025). Enhancing statistical validity and power in hybrid controlled trials: a randomization
  inference approach with conformal selective borrowing. ICML 2025; arXiv 2410.11713.
- MDS-1 adapter `stat_ai/master_dataset/adapters/M8_srEC.md` and `reference/run_M8_srEC.R` header (quirks, timings).
