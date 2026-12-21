# A1 — Power prior with fixed a0

Register id: `PP_FIXED` (status `ready`, binary, continuous and survival) in `src/dynborrow/register/methods.yaml`.
Review row A1 of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [1] Ibrahim & Chen 2000, [2] Ibrahim et al. 2015).

**Method.** The historical likelihood raised to a fixed power a0 in [0, 1] is used as the prior for the current
control parameter: a0 = 0 ignores the history, a0 = 1 pools it. a0 is chosen before seeing the current data and is
not updated by them, so there is no adaptation to prior-data conflict. For a binary control rate with a Beta(a, b)
initial prior the posterior is Beta(a + a0·x_h + x_c, b + a0·(n_h − x_h) + n_c − x_c).

## Candidate code (up to three, most widely used / closest to the method authors first)

| # | Name | Kind | Version (snapshot / CRAN now / loaded here) | URL (checked 2026-10-19) | Endpoints | Snapshot |
|---|---|---|---|---|---|---|
| 1 | BayesPPD (`two.grp.fixed.a0`, `glm.fixed.a0`) | cran (Ibrahim group; Rcpp) | 1.1.3 / 1.1.3 / 1.1.3 (engines renv) | https://cran.r-project.org/package=BayesPPD (200) · mirror https://github.com/cran/BayesPPD (200) | binary, continuous, count, uncensored exponential | `codebase/packages/BayesPPD` |
| 2 | hdbayes (`glm.pp`, `pwe.pp`, `aft.pp`, `curepwe.pp`) | cran (Alt, Ibrahim et al.; CmdStan) | 0.2.0 / 0.2.0 / not installable here | https://github.com/ethan-alt/hdbayes (200) · https://cran.r-project.org/package=hdbayes (200) | binary, continuous, count (any GLM family), survival (PWE, AFT, cure) | `codebase/packages/hdbayes` |
| 3 | psborrow2 (`borrowing_fixed_power_prior`) | cran (Genentech; CmdStan) | 0.0.5.1 / 0.0.5.1 / not installable here | https://github.com/Genentech/psborrow2 (200) · https://cran.r-project.org/package=psborrow2 (200) | binary (logistic), continuous (normal), survival (Exp, WeibPH, PWE); no count | `codebase/packages/psborrow2` |

Other code for this row, not in the top three (all snapshotted): BayesPPDSurv 1.0.5 loaded here (snapshot 1.0.4; CRAN
1.0.5 published 2026-09-28; stratified PWE survival, `phm.fixed.a0`; note it has no switch to stop borrowing on the
treatment effect); StudyPrior 0.0.16 (`binom.PP.FIX`, closed-form Beta; GitHub only); powerprior 1.0.0 (conjugate normal,
CRAN); BayesCTDesign 0.6.1 (design simulation only; returns a penalized-likelihood mode, not a posterior); the three
psioda design repositories (`codebase/packages/psioda_hist_control`, `psioda_hist_cure_rate`, `psioda_treatment_effect`,
SAS programs behind Psioda & Ibrahim 2018/2019 design papers — not runnable here, no SAS).

`PowerPriorEAP_Polak` (unclassified snapshot) was checked and does **not** belong to A1 or A2: `03Estimation.R`
`estimateProPP` is a propensity-score-weighted *normalized* power prior for a binomial outcome: δ is drawn by
accept-reject from its analytic marginal (ratio of Beta functions, lines 88–110) with each external patient's
likelihood additionally weighted by a rescaled propensity score, plus an `estimateMPP` comparator that just calls `NPP::BerNPP_MCMC`. That is a
covariate-aware (Group B, B1 PS-integrated power prior) method; it should be classified under B1 or parked, not here.

## What we use and why

**Binary and continuous (PP_FIXED 2.0): hdbayes `glm.pp`** through `engines/R/35_engine_power_prior_hdbayes.R`
(Steve, 2026-12-20): a regression power prior, logistic or normal with one variance for all patients, with the
participant-level covariates when the data have them, one a0 per historical study, only the control borrowed
(docs/design/POWER_PRIOR_HDBAYES.md, which also says why hdbayes and not psborrow2). It needs CmdStan.
**Reference engines**, kept for tests and benchmarks: the in-house closed form
`engines/R/10_engine_pp_fixed.R::engine_pp_fixed_analytic` (binary conjugate Beta; continuous with the arm sds known) and
**BayesPPD::two.grp.fixed.a0** through `engines/R/12_engine_bayesppd.R` — BayesPPD is the only implementation of this row
that has been checked against an external reference (SAS PROC MCMC; see `platform_todo_detail.md` T2), and it returns
the closed form.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard && Rscript codebase/methods/A1_pp_fixed/smoke_test.R
```

Historical 20/80, current control 13/30, treatment 18/30, a0 = 0.5, Beta(1, 1) priors. Last result (2026-10-19, this
Mac): status `ok`; control posterior Beta(24, 48), mean 0.3333, 95% CrI (0.2300, 0.4455); engine, BayesPPD 1.1.3 and
StudyPrior 0.0.16 (`binom.PP.FIX` prior density) agree exactly (difference 0); P(p_t > p_c) = 0.9938 (exact integral).
The hdbayes block is skipped on this Mac and runs wherever CmdStan is installed, e.g. Rockfish (where its output is approximate by design: N(0, 10²) prior on
the logit intercept instead of Beta(1, 1)). Runtime under 1 s.

## Endpoint gaps

| Endpoint | Platform engine | Code that exists | Gap |
|---|---|---|---|
| binary | ready: hdbayes `glm.pp` (logistic, covariates); closed form + BayesPPD as references (test-power-prior-hdbayes.R, test-pp-fixed-analytic.R) | BayesPPD, hdbayes, psborrow2, StudyPrior | none |
| continuous | ready: hdbayes `glm.pp` (normal, one variance estimated, covariates); the closed form with the arm sds known (`engine_pp_fixed_normal`) as reference (test-power-prior-hdbayes.R, test-continuous.R) | BayesPPD (separate variance per historical dataset), hdbayes, psborrow2, powerprior (common variance) | none |
| count | none | BayesPPD (Poisson), hdbayes (poisson GLM) | engine; paper side only GLM-general (no dedicated count application) |
| survival | ready (PP_FIXED 2.0, 2026-12-20): hdbayes `pwe.pp` (`engines/R/35_engine_power_prior_survival.R`), the proportional-hazards model of Psioda, Soukup & Ibrahim (2018); the previous Gamma-PWE engine (`engine_pp_fixed_survival`) stays as engine `analytic` | hdbayes (PWE, AFT, cure; CmdStan), BayesPPDSurv (PWE), psborrow2 (Exp, WeibPH, PWE) | per-study a0 only with engine analytic; not done: BayesPPDSurv (its normalized version does not share the baseline), psborrow2 (no normalized power prior). Comparison with the previous engine: `runs/survival_hdbayes/` and docs/design/SURVIVAL_ENDPOINT.md |

## TODOs

- T2 configurations C1–C4 and C8 (`platform_todo_detail.md` §5.1): closed-form cells and the three-package GLM
  comparison (hdbayes, BayesPPD, psborrow2) at a0 ∈ {0, .25, .5, .75, 1}; C8 needs CmdStan (Rockfish or any computer with CmdStan).
- T3-7: psborrow2 `borrowing_fixed_power_prior('ext', w)` vs `borrowing_full('ext')` + weight column (Rockfish).
- Run the hdbayes block of `smoke_test.R` on Rockfish and record the result.
- Add a count engine (Poisson-Gamma closed form); the continuous engine (normal, known variance) was added 2026-10-26.
- Reclassify `PowerPriorEAP_Polak` to B1 (or park it) in `codebase/packages/INDEX.csv` — not done here (outside this folder).
- Formalize `runs/` (see `runs/README.md`).
