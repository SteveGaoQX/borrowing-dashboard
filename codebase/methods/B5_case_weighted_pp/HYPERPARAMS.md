# B5 — Case-weighted power prior: hyperparameters

DRAFT — not yet reviewed

Chosen implementation: `cwpp()` in `code/cwpp.R`, the authors' supplement scripts (`code/supplement_2023-12-31/`)
written as a function. The "where" column names the `cwpp()` argument and the authors' file; defaults are the authors'
unless the row says otherwise.

| hyperparameter | where | meaning | default in supplement | how to choose | when to change |
|---|---|---|---|---|---|
| interval cut points | `cut`; 02A1: `cut.time.mod <- c(0, median(observed event times))` | PWE baseline: 2 intervals with equal numbers of events | median event time (n.seg = 3 → 2 intervals) | equal-events rule; more intervals need code changes (formulas, Stan data, `n.seg == 3` assumptions marked in comments) | long follow-up with clearly non-constant hazard |
| censoring partition | `cut_cen`; 02A1: `cut.time.cen <- c(0, median(external censoring times))` | censoring hazard model used in the predictive | median external censoring time | as authors | heavy or administrative censoring patterns |
| censoring count | `censoring`; 02A1: `glm(1 - nu ~ interval …)` on the split rows | which split rows count as a censoring in the censoring model | `"last_row"` (each patient's last row only; Steve's rule for the platform). The authors' `1 - nu` (`"authors"`) also counts every external patient still at risk at the censoring cut point | `"last_row"`; `"authors"` only to reproduce the published code | — |
| empty censoring interval | `cwpp()` only | guard: a censoring interval with no external censoring has no finite log-rate (glm stops near −22 and the draws break the KDE); then one rate is fitted for both intervals, and with no external censoring at all the predictive has none | on | — | — |
| covariates | `covariates`; 01B `cov.names <- c("age", "sex2")` | adjustment set in the PH model and the predictive | age, sex2 | prognostic covariates measured in both sources | always set to the study's set; Stan files hard-code two covariates |
| `idx_n` | `n_imp`; 01A | imputations of censored external rows in non-final intervals (averaged into a0) | 1 (comment: "default 20"); GitHub version 10 | larger reduces MC noise in a0 | production runs: ≥ 10 |
| `idx_a0_n` | `n_a0`; 01A | compatibility draws per row (parameter draws from N(β̂, V̂)) | 1 (comment: "default 5") | larger reduces MC noise | production runs: ≥ 5 |
| predictive draws | `n_draws`; 02-full-sims.R `rexp(1E4, …)` | draws per row for the KDE | 10 000 | fixed | rarely |
| KDE | `ks::kde(log(y))` | density estimate on the log time scale for Box's p-value | ks default bandwidth (plug-in) | as authors | the MDS-1 reference replaces it by a closed form for exponential predictives |
| `a0 == 0` guard | 02-full-sims.R | sets zero weights to 1e-6 | 1e-6 | — | — |
| shrinkage `rotate3(x, p)` | 01B: `2^(p−1)·sign(x−0.5)·|x−0.5|^p + 0.5` | pulls weights toward 0.5 (p > 1) — reduces the spread between typical and atypical rows | p = 3 (`pqList = "p3.0"`) | calibrate p and t jointly by simulation for type I error / power (paper §3; Web Appendix D) | new design or sample sizes. (GitHub version: `((2(x−0.5))^p + 1)/2`, equal for odd integer p, undefined for non-integer p.) |
| discount `g(x, q)` | 01B: `1/(1 + exp(−200·(x − q)))`, x = 2·mean(a0) | switches borrowing off when the mean weight falls below q/2 | q = t ∈ {0.99, 0} (`tList`); slope 200 hard-coded | calibrate with p (above); t = 0 means no discount | MDS-1 pinned t = 0.95 from the GitHub grid |
| final weights | `weights`; 02-full-sims.R | trial rows 1, external rows `rotate3(a0, p) · g(2·mean(a0), t)`; variants a0 (raw), fixed 0 / 0.25 / 0.5 / 0.75 / 1 | all variants are computed | report the calibrated variant; fixed weights are fences | — |
| CI / test | 02-full-sims.R | Wald interval `exp(γ̂ ± qnorm(0.975)·se)` from the weighted GLM; "power" = upper < 1 | one-sided 0.025 | protocol | — |
| Stan commensurate comparator | not in `cwpp()`; 02B, `com_cauchy.stan` | δ ~ N(0, σ_δ), σ_δ ~ Cauchy(0, 0.3) on the external-vs-trial drift; improper flat priors elsewhere; 2 chains, 500 warmup + 2500 sampling | run_com = TRUE in 01A | — | needs CmdStan (Rockfish) |

## Settings used in `smoke_test.R` (2026-10-19)

- Everything from the authors' 01A/01B unchanged (idx_samp = 500, idx_n = 1, idx_a0_n = 1, trt_n = 200,
  ctrl_n = 100, p = 3, t ∈ {0.99, 0}); `run_com` = FALSE on this Mac (TRUE automatically where cmdstanr + CmdStan exist).
- Scenario cells of the authors' design: `idx_scale` = 18 (drift scale 0, T1E = 0, X3 = 1, low censoring, no
  treatment delay, h_n = 100) and 21 (same but drift scale log 3). Seeds as in the authors' code:
  `set.seed(23 * (mod(idx_scale, 800) * 500 + 1))`.
- Results (true HR 0.729): no drift — mean a0 0.440, case-weighted HR 0.632 [0.510, 0.784], discounted (p3, t0.99)
  0.665 (= no borrowing, because 2·mean(a0) = 0.88 < 0.99), full borrowing 0.682; drift ×3 — mean a0 0.424,
  case-weighted HR 0.644, discounted 0.718 (= no borrowing), full borrowing 0.511.
