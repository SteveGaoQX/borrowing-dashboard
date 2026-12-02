# B10 SREC — hyperparameters

Sources: Gao et al. (2025), Biometrika 112(2):asae069 (arXiv 2306.16642v2; continuous); Gao et al. (2025), ICML
(arXiv 2410.18409v2; survival); Zhu, Yang & Wang (2025), ICML (arXiv 2410.11713; intFRT); SelectiveIntegrative 2.0 in
`codebase/packages/SelectiveIntegrative_Gaochenyin`.

## Survival (srEC_Surv)

- **ν: (b).** The paper only says the penalty "can be the adaptive lasso" (Sec. 3.3, Sec. 4); no ν, nothing varied.
  Code: ν = 1 (`srEC_Surv.R` line 605). Keep 1.
- **λ range (lambda.min.ratio 0.005): (a) and (b).** Larger λ shrinks more bias terms to 0, so more ECs are borrowed.
  The paper gives no λ rule or range (Algorithm 1, Sec. 3.3). The code picks λ on glmnet's path by the smallest bias² +
  variance of the RMST (lines 616–660); the range only limits how strict selection can be. Keep fixed; settable only for
  a sensitivity check. nlambda = 10 is (c).
- **RMST horizon τ (last point of k_grid): estimand.** The event rate at τ should exceed 10 % (Sec. 3.3); τ = 2 in
  Sec. 4, 6 months in Sec. 5. The spacing of k_grid is (c); the paper has no grid.

## Continuous (srEC)

- **ν and λ: (a) and (b).** Penalty |b_i| / |b̂_i|^ν, "two tuning parameters" chosen "by minimizing the mean square
  error using cross validation" (Sec. 2.3). Code: ν from {1, 2} and λ from 100 values between n^−(1+ν/5)/2 and n^−0.1,
  both by the smallest estimated MSE (`srEC.R` lines 182–295). Data-driven, not tuned.
- **Learner (method): modelling choice.** Linear models in the simulations, with a boosting variant as a second
  estimator (Sec. 3, Table 1(b)). Fix glm.
- **selective = FALSE:** the ACW estimator with all ECs (Table 1(b)); a diagnostic.

## Binary

srEC has no binary version. intFRT's `ec_borrow()` is a different method: its paper picks γ by the smallest estimated
MSE over {0, 0.1, ..., 1} (Sec. 3.3, Algorithm 1); 0.6 is only one fixed comparison (Appendix C.3, Fig. 5), and type I
error "remains controlled with all selection thresholds" there. Binary is out of scope for B10.

**Conclusion:** nothing to tune (ν, λ chosen from the data, τ part of the estimand); fix ν = 1, lambda.min.ratio
0.005, glm.

## Reference

## `srEC(data_rt, data_ec = NULL, rt.ctrl, hc.ctrl, method = "gbm", selective = TRUE, ...)` — continuous

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `data_rt` | list(X = design matrix incl. intercept column, A, Y, optional `prob_A`) | — | supply `prob_A` (known randomization probability) if available; otherwise a logistic PS is fitted on X | — |
| `data_ec` | list of EC lists (X, Y, A = 0); several EC sources allowed | NULL (trial only) | one list per external source | — |
| `method` | caret learner for the outcome models (trial: Y ~ 0 + . + A·(.); ECs) | `"gbm"` | `"glm"` / `"lm"` for linear outcome; flexible learners for nonlinear but slower | small samples → linear |
| `rt.ctrl`, `hc.ctrl` | caret `trainControl` for trial and EC outcome models | 10-fold CV | defaults | speed (`method = "none"` for fixed tuning) |
| `selective` | TRUE = adaptive-lasso selection; FALSE = return AIPW and ACW with all ECs | TRUE | TRUE | diagnostics |
| ν (`nu.vector`) | adaptive-lasso weight exponent, chosen from {1, 2} by the MSE trade-off | c(1, 2), hard-coded in 2.0 (argument in v0.5) | as is | — |
| λ grid | 100 values from n^−(1+ν/5)/2 to n^−0.1 (2.0) | hard-coded in 2.0; `min.lambda` argument in v0.5 | as is | v0.5 only |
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

## intFRT `ec_borrow(data.rct, data.ec, outcome.type, method, gamma.select = 0.6, n.fisher = 0, n.boot = 0, ...)`

`method` (one of NbUnadj, NbCovAdj, Naive, OM, IPW, sIPW, CW, AIPW, ACW, CfAIPW, CfACW; one per call),
`gamma.select` (conformal selection threshold; `compute_ada_gamma()` picks it adaptively by MSE),
`n.fisher` (FRT randomizations; 0 = none, the manual recommends 5000), `n.boot`, `outcome.regressor` / `ps.regressor`
(`Regressor("glm", …)` by default), `seed`. Models are passed through `dataInput(rct, ec, models = list(outcome, ps,
ss, cf))`.

## Settings used in `smoke_test.R` (2026-10-19)

- Data seed 20261019; trial n = 300 with P(A = 1) = 2/3; 300 ECs with X1 mean 0.3; 30 % of ECs biased (continuous +2;
  survival hazard × 2; binary logit + 1.5).
- `srEC(data_rt = list(X = cbind(1, X), A, Y), data_ec = list(list(X = cbind(1, X_ec), A = 0, Y = Y_ec)), method = "glm")`.
- `srEC_Surv(..., k_grid = 1:4, X.pred.R = X.pred.A = X.pred.c = c("X1","X2","X3"), X.pred.f = c("A","X1","X2","X3"))`;
  follow-up U(4, 8).
- v0.5: `dataInput(df, outcome.model = Y ~ A*X1 + A*X2 + A*X3, ps.model = A ~ X1 + X2 + X3)`, `srEC(..., method = "glm")`.
- intFRT: `dataInput(rct, ec, models = list(outcome = Y ~ A*(X1 + X2 + X3), ps = A ~ 1, ss = ~ X1 + X2 + X3,
  cf = ~ X1 + X2 + X3))`; `ec_borrow(..., outcome.type = "bin", method = "NbCovAdj" / "CfAIPW", gamma.select = 0.6,
  n.fisher = 0, seed = 7)`.
