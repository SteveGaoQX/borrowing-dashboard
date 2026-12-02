# B2 PSCL — hyperparameters

## For the comparison page

Sources: Wang et al. (2020), J Biopharm Stat 30(3):495–507 (single arm); Chen et al. (2020), J Biopharm Stat
30(3):508–520 (RCT control arm); Li et al. (2022), Stat Biosci 14:79–89 (PMC8214051); runs/7–8.

- **total_borrow (A): (a).** "Elicited as a fixed constant ... based on clinical and regulatory considerations" (Chen
  et al. Sec. 2.4, p. 513). Not fixed: A = 50, 100 with 200 / 100 patients and 70, 140 with 280 / 140, i.e. final
  ratio 4:3 or 1:1 (p. 515); A = 87 in the example (p. 516); 10 % and 20 % of n1 in Wang et al. (p. 500). A does not
  react to conflict, so type I error under drift grows with it. Range: A / n_c ∈ {0, 0.25, 0.5, 0.75, 1}.
- **n_strata: modelling choice.** S = 5 against S = 1 in all simulations (Chen p. 515; Wang p. 500); 5 strata cut the
  bias everywhere. Li et al.: may differ from five for balance (Sect. 3). runs/7: 10 strata make the A = 0 test
  anti-conservative (0.057–0.058), 3 leave a residual bias. Fix 5.
- **allocation: modelling choice.** λ_s = min(A r_s / Σ r, n_s0) (Chen Eq. 11; Wang Eq. 6). Chen et al. call the
  inverse (1 − r_s) version "slightly better" without showing results (p. 516). With psrwe's min_n0 rule it borrows
  from strata psrwe ignores and loses the share of empty ones (runs/8). Fix distance.
- **stderr_method: inference choice.** Stratum-wise jackknife (Chen Sec. 2.5, Eq. 13; Wang Eq. 3, 8). jk's SE/SD is
  0.95–1.01, cjk's 1.37–1.56 (runs/8). Fix jk.
- **Platform-fixed settings.** Logistic PS (Li Sect. 2) and ovl (Chen Eq. 10): same as the papers. Trimming and cut
  points differ: the papers use the PS of all current-study patients, both arms ([min E1, max E1], equal numbers per
  stratum; Chen Sec. 2.4, p. 512); stra_ctl_only = TRUE makes psrwe use the current controls only (`psrwe_est`,
  `rwe_cut(d1_ps, ...)`). Same in expectation under randomisation; worth stating in the docs. min_n0 = 10 is psrwe's,
  not in the papers.

**Conclusion:** tune total_borrow only; fix n_strata 5, distance, jk. PSCL has no (b) setting.

## Reference table

Defaults from psrwe 3.2-2 and the platform adapter
(`engines/R/16_engine_pscl.R`, params_schema of `PSCL` in methods.yaml). "Exposed" = settable through the register.

| Hyperparameter | Meaning | psrwe default | Platform (exposed?) | How to choose / when to change | Smoke test |
|---|---|---|---|---|---|
| PS model (`v_covs`, `ps_fml`, `ps_method`) | logistic regression of current-trial membership on the covariates | main effects, `"logistic"` | main effects of all dataset covariates, logistic (not exposed) | pre-specify every prognostic covariate that may differ between sources; check balance (SMD within strata < 0.1) | x1–x4 |
| `nstrata` (S) | number of PS strata, cut at quantiles of the current-control PS | 5 | `n_strata`, 1–10, default 5 (exposed) | 5 (papers); fewer when current controls per stratum < ~10 (the Wald test is anti-conservative there, FINDINGS finding 4). runs/7: 10 strata with 50 controls give type I 0.057–0.058 at A = 0; 3 strata leave a small residual bias under imbalance; 5 was the best of the three | 5 |
| `stra_ctl_only` | cut strata on current controls only | TRUE | TRUE (not exposed) | TRUE is psrwe's default; the RCT PSKM paper (B3) cuts on the whole trial | TRUE |
| `trim_ab` | trim external patients with PS outside the current-control range | `"both"` | `"both"` (not exposed) | keep | both |
| `total_borrow` (A) | external patients' worth of information to borrow in total | required | `total_borrow` ≥ 0, required (exposed) | fix before seeing outcomes; the PSKM paper's design used A = n_c (per the MDS-1 M7 adapter), so A ≤ n_c is a natural ceiling; **run a grid** (e.g. 0, n_c/2, n_c) because A does not react to conflict | 0 and 40 |
| `method` (allocation) | split of A: overlap r_s / Σr (`distance`), (1/(1 − r_s)) / Σ (`inverse_distance`), by current or external stratum size | `"distance"` | `allocation` ∈ {distance, inverse_distance} (exposed) | distance borrows more where the populations overlap; inverse_distance spreads more evenly, but gives a share to strata psrwe ignores and to empty strata (undefined SE in 35–37 % of replicates under poor overlap, runs/7; psrwe bug, runs/8): distance only | distance |
| `metric` | per-stratum similarity used for the split | `"ovl"` (overlapping coefficient of the PS densities; also ksd, astd, std, abd, ley, mhb, omkss) | ovl (not exposed) | keep ovl | ovl |
| `min_n0` | strata with fewer external patients get overlap 0 (borrow nothing) | 10 | 10 (not exposed; flagged in diagnostics) | raise for noisy strata | 10 |
| `outcome_type` | binary or continuous | continuous | from the dataset: binary or continuous (not exposed; runs/5, runs/7) | — | binary |
| `stderr_method` | SE: `jk` (jackknife within stratum, PS/strata/A_s fixed), `sjk` (simple jackknife of the combined estimate), `cjk` (complex: refits PS and borrowing), `sbs` / `cbs` (bootstrap), `none` | `jk` | `jk` only (exposed). runs/6 (2026-11-27): sjk, cjk, sbs and cbs equal independent computations; cbs gives NA treatment / effect SEs when a resample's refit has a stratum without treated patients | jk. cjk computes correctly (runs/6) but its SE is 1.37–1.56 × the empirical SD, coverage 0.98–0.99 (runs/8): not offered | jk |
| `n_bootstrap` | bootstrap replicates for sbs/cbs | 200 | not exposed | ≥ 1000 if used | — |
| `method_ci`, `conf_int` (psrwe_ci) | interval type and level | `"wald"`, 0.95 (also `"wilson"`) | Wald, `execution.credible_level` (0.95) | Wald (validated); Wilson is untested here | wald, 0.95 |
| diagnostic thresholds | heuristics for flags: abs(SMD) 0.1, stratum overlap 0.5, trimmed fraction 0.2, min external per stratum 10 | — | `PSCL_THRESHOLDS` in the adapter | heuristics, not decision rules | defaults |

## Exact smoke-test settings

`examples/datasets/synthetic_pscl_imbalanced_v1`; `run_configuration()` with params
`{total_borrow: A, n_strata: 5, allocation: "distance", stderr_method: "jk"}` for A ∈ {0, 40}; execution seed 7,
level 0.95. No randomness in the estimator.
