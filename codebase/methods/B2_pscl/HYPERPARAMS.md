# B2 PSCL — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). Defaults from psrwe 3.2-2 and the platform adapter
(`engines/R/16_engine_pscl.R`, params_schema of `PSCL` in methods.yaml). "Exposed" = settable through the register.

| Hyperparameter | Meaning | psrwe default | Platform (exposed?) | How to choose / when to change | Smoke test |
|---|---|---|---|---|---|
| PS model (`v_covs`, `ps_fml`, `ps_method`) | logistic regression of current-trial membership on the covariates | main effects, `"logistic"` | main effects of all dataset covariates, logistic (not exposed) | pre-specify every prognostic covariate that may differ between sources; check balance (SMD within strata < 0.1) | x1–x4 |
| `nstrata` (S) | number of PS strata, cut at quantiles of the PS of all current participants | 5 | `n_strata`, 1–10, default 5 (exposed) | 5 (papers); fewer when current controls per stratum < ~10 (the Wald test is anti-conservative there, FINDINGS finding 4). runs/7: 10 strata with 50 controls give type I 0.057–0.058 at A = 0; 3 strata leave a small residual bias under imbalance; 5 was the best of the three | 5 |
| `stra_ctl_only` | cut strata (and trim) on current controls only (TRUE) or on all current participants (FALSE) | TRUE | FALSE (not exposed) | FALSE as in Chen et al. 2020 (strata and trimming on the whole current trial); the overlap r_s is still computed from current controls only, which psrwe fixes for an RCT and no argument changes | TRUE (smoke test predates the change) |
| `trim_ab` | trim external patients with PS outside the range of the current trial | `"both"` | `"both"` (not exposed) | keep | both |
| `total_borrow` (A) | external patients' worth of information to borrow in total | required | `total_borrow` ≥ 0, required (exposed) | fix before seeing outcomes; the PSKM paper's design used A = n_c (per the MDS-1 M7 adapter), so A ≤ n_c is a natural ceiling; **run a grid** (e.g. 0, n_c/2, n_c) because A does not react to conflict | 0 and 40 |
| `method` (allocation) | split of A: overlap r_s / Σr (`distance`), (1/(1 − r_s)) / Σ (`inverse_distance`), by current or external stratum size | `"distance"` | `distance` only (not exposed) | distance is the paper's rule. inverse_distance was offered until it was removed: it gives a share to strata psrwe ignores (fewer than 10 external) and can give an undefined SE (35–37 % of replicates under poor overlap, runs/7) | distance |
| `metric` | per-stratum similarity used for the split | `"ovl"` (overlapping coefficient of the PS densities; also ksd, astd, std, abd, ley, mhb, omkss) | ovl (not exposed) | keep ovl | ovl |
| `min_n0` | strata with fewer external patients get overlap 0 (borrow nothing) | 10 | 10 (not exposed; flagged in diagnostics) | raise for noisy strata | 10 |
| `outcome_type` | binary or continuous | continuous | from the dataset: binary or continuous (not exposed; runs/5, runs/7) | — | binary |
| `stderr_method` | SE: `jk` (jackknife within stratum, PS/strata/A_s fixed), `sjk` (simple jackknife of the combined estimate), `cjk` (complex: refits PS and borrowing), `sbs` / `cbs` (bootstrap), `none` | `jk` | `jk` only (exposed). runs/6 (2026-11-27): sjk, cjk, sbs and cbs equal independent computations; cbs gives NA treatment / effect SEs when a resample's refit has a stratum without treated patients | jk; cjk (validated, runs/6) to include PS-estimation uncertainty: effect SE 12–45 % larger than jk, about 8 s for 450 participants | jk |
| `n_bootstrap` | bootstrap replicates for sbs/cbs | 200 | not exposed | ≥ 1000 if used | — |
| `method_ci`, `conf_int` (psrwe_ci) | interval type and level | `"wald"`, 0.95 (also `"wilson"`) | Wald, `execution.credible_level` (0.95) | Wald (validated); Wilson is untested here | wald, 0.95 |
| diagnostic thresholds | heuristics for flags: abs(SMD) 0.1, stratum overlap 0.5, trimmed fraction 0.2, min external per stratum 10 | — | `PSCL_THRESHOLDS` in the adapter | heuristics, not decision rules | defaults |

## Exact smoke-test settings

`examples/datasets/synthetic_pscl_imbalanced_v1`; `run_configuration()` with params
`{total_borrow: A, n_strata: 5, allocation: "distance", stderr_method: "jk"}` for A ∈ {0, 40}; execution seed 7,
level 0.95. No randomness in the estimator.
