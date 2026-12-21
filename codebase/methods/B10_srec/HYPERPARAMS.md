# B10 — srEC selective borrowing: hyperparameters

DRAFT — not yet reviewed

Chosen implementation: SelectiveIntegrative 2.0 (Gaochenyin) — `srEC()` and `srEC_Surv()`. No binary.

## What the Studio (method SREC) sets

| setting | Studio value | where it comes from |
|---|---|---|
| covariates | every covariate listed in the upload, main effects, in all models (`X` with an intercept column for `srEC`; `X.pred.R` = `X.pred.A` = `X.pred.c` = all, `X.pred.f` = A + all for `srEC_Surv`). The outcome and the design columns (id, source, arm, study, time, event) are refused as covariates. Survival needs at least two: with one, `srEC_Surv` takes `dat[, "X1"]` without `drop = FALSE`, the column loses its name and the Cox prediction fails | no selection of covariates in the papers' code |
| external studies | continuous: exactly one (`srEC` calibrates each element of `data_ec` separately; the Eq. (4) SE and the bootstrap wrapper are written for one). Survival: every external study must be participant-level; they are pooled into one `data_ec` (`srEC_Surv` takes one) | — |
| `method` (continuous outcome learner) | `"glm"` | the package default `"gbm"` is not installed and is slow; the smoke test, runs/5 and Lang Lang's wrapper use glm |
| `se_method` (continuous) | `eq4` (default) or `bootstrap` | Steve 2026-12-20 |
| `n_boot` | 100 (continuous bootstrap, as RWD_lang), 50 (survival, as the paper) | — |
| `n_grid` (survival) | 10 equal steps up to t*: `k_grid` = t* · (1..n_grid) / n_grid, the last point set to t* exactly; t* at most the shorter of the two current arms' longest follow-up | srEC_Surv's RMST is the trapezoid rule on c(0, k_grid); finer is closer to the exact RMST and slower. One fit on 300 current + 300 external patients at 10 steps: 11.7 s on the Mac mini, where the Studio runs, so the default 51 fits (n_boot 50) take about 10 minutes. On one Skipjack core: 16 s at 4 steps, 29 s at 10, 55 s at 20, 111 s at 40 (the default about 25 minutes there). The runner stops a method after 30 minutes The first step t*/n_grid must not be before the earliest follow-up time: `srEC_Surv` looks up the cumulative hazard with `findInterval`, which gives index 0 there and the fit fails. The engine refuses it; a bootstrap resample where it happens is counted and named in a warning |
| `prob_A` | not given: the package fits a logistic PS on the trial | package default |

## `srEC(data_rt, data_ec = NULL, rt.ctrl, hc.ctrl, method = "gbm", selective = TRUE, ...)` — continuous

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `data_rt` | list(X = design matrix incl. intercept column, A, Y, optional `prob_A`) | — | supply `prob_A` (known randomization probability) if available; otherwise a logistic PS is fitted on X | — |
| `data_ec` | list of EC lists (X, Y, A = 0); several EC sources allowed | NULL (trial only) | one list per external source | — |
| `method` | caret learner for the outcome models (trial: Y ~ 0 + . + A·(.); ECs) | `"gbm"` | `"glm"` / `"lm"` for linear outcome; flexible learners for nonlinear but slower | small samples → linear |
| `rt.ctrl`, `hc.ctrl` | caret `trainControl` for trial and EC outcome models | 10-fold CV | defaults | speed (`method = "none"` for fixed tuning) |
| `selective` | TRUE = adaptive-lasso selection; FALSE = return AIPW and ACW with all ECs | TRUE | TRUE | diagnostics |
| ν (`nu.vector`) | adaptive-lasso weight exponent, chosen from {1, 2} by the MSE trade-off | c(1, 2), hard-coded in 2.0 | as is | — |
| λ grid | 100 values from n^−(1+ν/5)/2 to n^−0.1 (2.0) | hard-coded in 2.0 | as is | — |
| `...` | passed to `caret::train` | — | — | — |

## `srEC_Surv(data_rt, data_ec, k_grid, X.pred.R, X.pred.A, X.pred.c, X.pred.f)` — survival

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `data_rt` | data.frame with Y (time), D (event 0/1), A, covariates; optional column `prob_A` | — | — | — |
| `data_ec` | data.frame with Y, D, covariates (no A; the function adds A = 0) | — | pool all EC sources | — |
| `k_grid` | time grid for survival curves; the **last** value is the RMST horizon τ and the time used for selection | — (README example 1:4; MDS-1 seq(2, 24, 2)) | uniform grid, τ within follow-up with event rate at τ > 10 % (paper requirement, per MDS-1 adapter); finer grid = slower | spacing h shifts the lasso response by +h/2 (quirk) — keep h fixed when comparing |
| `X.pred.R` | covariates of the trial-membership (R) logistic model | c("X1","X2","X3") | covariates that differ between sources | always set to your names |
| `X.pred.A` | covariates of the treatment PS model (if `prob_A` absent) | c("X1","X2","X3") | — | — |
| `X.pred.f` | **event** Cox model covariates (must include "A") — roxygen calls this the censoring model; the code uses it for events | c("A","X1","X2","X3") | prognostic covariates + A | — |
| `X.pred.c` | **censoring** Cox model covariates (must not include "A") | c("X1","X2","X3") | — | — |
| hard-coded | ν = 1, glmnet nlambda = 10, lambda.min.ratio = 0.005, survival-probability floor 1e-8, prob.R capped [0.01, 0.99] in the subset fits | — | — | needs a fork |
| bootstrap B (outside the function) | SE / CI | none in code; paper B = 50 | stratified by source and arm | always for inference |

## Settings used in `smoke_test.R` (2026-10-19)

- Data seed 20261019; trial n = 300 with P(A = 1) = 2/3; 300 ECs with X1 mean 0.3; 30 % of ECs biased (continuous +2;
  survival hazard × 2).
- `srEC(data_rt = list(X = cbind(1, X), A, Y), data_ec = list(list(X = cbind(1, X_ec), A = 0, Y = Y_ec)), method = "glm")`.
- `srEC_Surv(..., k_grid = 1:4, X.pred.R = X.pred.A = X.pred.c = c("X1","X2","X3"), X.pred.f = c("A","X1","X2","X3"))`;
  follow-up U(4, 8).
