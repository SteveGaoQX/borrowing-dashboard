# B3 PSKM — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). Defaults from psrwe 3.2-2; "M7" = the pinned MDS-1 settings
(`stat_ai/master_dataset/adapters/M7_PSKM.md`, `reference/run_M7_PSKM.R`).

| Hyperparameter | Meaning | psrwe default | M7 pinned | How to choose / when to change | Smoke test |
|---|---|---|---|---|---|
| `v_covs`, `ps_fml`, `ps_method` | PS model of study membership | all covariates linear, logistic | X1–X5 linear, logistic | all baseline covariates, including those that only drive censoring (paper §3.2 per M7) | x1–x3 |
| `nstrata` (K) | number of PS strata | 5 | 5 | 5; K = 1 only as the no-stratification reference / degenerate check | 5 (and 1 in the check) |
| `stra_ctl_only` | cut strata on current controls only (TRUE) or the whole current trial (FALSE) | TRUE | FALSE | FALSE for an RCT, as in the paper (M7); overlap r_k is still computed on current controls vs external | FALSE |
| `trim_ab` | trim external patients outside the current PS range | `"both"` | `"both"` | keep | both |
| `total_borrow` (A) | external patients' worth of information | required | 100 | the paper set A equal to the concurrent control size (M7 notes); run a grid | 50 (0 in the check) |
| `method` (allocation) | split of A across strata | `"distance"` | distance | as B2 | distance |
| `metric`, `min_n0` | overlap measure; minimum external per stratum | `"ovl"`, 10 | ovl, 10 | keep | ovl, 10 |
| `pred_tp` (τ) | landmark time for S(τ), log-rank up to τ, RMST up to τ | required | 12 months | clinically pre-specified, within follow-up of both sources | 12 |
| `v_time`, `v_event` | time and event (1 = event) columns | "time", "event" | time, event | — | time, event |
| `stderr_method` | `naive` (survfit's: Greenwood, or infinitesimal jackknife with borrowing), `jk`, `sjk` (simple jackknife of the combined estimate; paper Appendix A.1), `cjk` (refits PS), `sbs`/`cbs` (bootstrap), `none` | `naive` | sjk primary, naive secondary | sjk for the RCT effect (paper's jackknife column); naive for speed; cjk / bootstrap are slow | sjk for KM; naive for log-rank / RMST and the check |
| `n_bootstrap` | bootstrap replicates | 200 | — | ≥ 1000 if used | — |
| `psrwe_outana`: `method_ci` | Wald or Wilson | wald | wald | wald | wald |
| `conf_type` | transformation for single-curve intervals | log_log | log_log | log_log for S(t) of one arm | default |
| `conf_int` | level | 0.95 | 0.95 | — | 0.95 |
| `alternative`, `mu` | test direction and null value | "less", 0 (first of the choices) | two_sided, 0 | pre-specify; note the default is "less" | two_sided, 0 |
| `method_pval` | wald, score, score_weighted | wald | wald | wald | wald |

## Exact smoke-test settings

Seed 20261019; simulated data as in the script header; `psrwe_est(nstrata = 5, stra_ctl_only = FALSE, trim_ab = "both",
ps_method = "logistic")`, `psrwe_borrow(total_borrow = 50, method = "distance")`, τ = 12; KM with `sjk`, log-rank and
RMST with `naive`; degenerate check `nstrata = 1, total_borrow = 0`, naive. MDS-1 part: M7 pinned settings above
(A = 100, `metric = "ovl"`, `min_n0 = 10`), replicate 1, setting `null`, sjk and naive.
