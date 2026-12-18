# B1 — PS-integrated power prior (PS-PP)

Register id: `PS_PP` (status `deferred`, binary) in `src/dynborrow/register/methods.yaml`.
Review row B1 of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [46] Wang et al. 2019, [47] Lu et al. 2022;
IPW / empirical-Bayes variants [66] [67]; survival code side: beastt, method paper Psioda et al. 2025).

**Method.** External controls are first made comparable to the current trial with a propensity score (PS) for trial
membership, and only then used as a power prior for the current control parameter. Two different constructions live in
this row and **must not be presented as one method** (platform_todo_draft.md, B1):

- **psrwe route (Wang 2019 / Lu 2022):** cut the PS into strata, trim external patients outside the current PS range,
  fix a total borrowing budget A (in "external patients' worth"), split A across strata by PS overlap, and raise the
  external likelihood in stratum s to a_s = min(1, A·r_s / n_ext,s). Strata are combined with current-trial weights.
- **beastt route (Psioda et al. 2025, GSK):** no strata; every external control gets an ATT inverse-probability weight
  e/(1−e) (raw, not normalised), the weighted likelihood forms the power prior, and a 50/50 robust mixture with a vague
  component lets the current data down-weight the prior when they conflict (dynamic; psrwe's fixed route is not).

## Candidate code (most official / most used first)

| # | Name | Kind | Version: snapshot / CRAN now / loaded here | URL (curl -sI, 2026-10-19) | Endpoints | Snapshot |
|---|---|---|---|---|---|---|
| 1 | psrwe `psrwe_powerp` (fixed or random a), `psrwe_powerp_watt` (IPW/ATT variants) | cran; authors of [46][47] (FDA CDRH) | 3.2 (GitHub master, commit e22c84c, 2024-07-16) / 3.2-2 (published 2026-08-21) / **3.2-2** (engines renv) | https://github.com/olssol/psrwe (200) · https://cran.r-project.org/package=psrwe (303 → CRAN page) | binary, continuous (no count, no survival power prior) | `codebase/packages/psrwe` |
| 2 | beastt `calc_prop_scr` → `calc_power_prior_{beta,norm,weibull}` → `robustify_*` → `calc_post_*` | cran; GSK, package of Psioda et al. 2025 | 0.0.3.9000 (GitHub dev, commit d265759, 2026-04-20) / 0.0.3 (2025-05-15) / **0.0.3** (codebase/.library) | https://github.com/GSK-Biostatistics/beastt (200) · https://cran.r-project.org/package=beastt (303) · docs https://gsk-biostatistics.github.io/beastt/ (200) | binary, normal, time-to-event (Weibull) | `codebase/packages/beastt` |
| 3 | psborrow2 (`weight_var =` per-patient weights, e.g. ATT weights from MatchIt; vignette 5 "Incorporating propensity scores analysis") | cran; Genentech | 0.0.5.1 / 0.0.5.1 / not installed (needs CmdStan) | https://github.com/Genentech/psborrow2 (200) · https://cran.r-project.org/package=psborrow2 (303) | binary, continuous, survival (Exp, Weibull PH, PWE) | `codebase/packages/psborrow2` |

Other code, not in the top three: `codebase/packages/PowerPriorEAP_Polak` (authors' scripts for Polak et al. 2023,
arXiv 2306.01557, https://github.com/TobiasPolak/PowerPriorEAP (200)): a PS-weighted *normalized* power prior for a
binary outcome (`03Estimation.R::estimateProPP`); the A1 round-1 agent flagged it as belonging to B1. Not run here.
Ref [67] (Wang, Zhang & Tiwari 2024, IPW + Bayesian bootstrap + EB power prior) has R code in its appendix: not saved.

**Version notes (checked by deparsing every function of the snapshot against the loaded namespace):**
- psrwe snapshot 3.2 ≠ loaded 3.2-2 for this row: in 3.2-2 `psrwe_powerp` / `get_stan_data` gained a `prioronly`
  option, `psrwe_powerp(seed =)` **no longer restores the caller's RNG state** (it calls `set.seed` and leaves it), and
  `rwe_ana_bin` (used by `psrwe_powerp_watt(mcmc_method = "analytic")`) changed its initial Beta prior from (0.01, 0.01)
  to (1, 1). `psrwe_compl_watt` exists only in the snapshot. Survival and composite-likelihood functions are identical.
- beastt snapshot 0.0.3.9000 ≠ loaded 0.0.3: the dev version adds input checks (binary response / positive times /
  0-1 event) to `calc_power_prior_*` and `calc_post_weibull`, and `correct_weights` renormalises mixture weights; the
  numerical formulas are unchanged.
- The review table calls beastt's survival model "WeibPH". In the code (`calc_post_weibull`, vignette `tte.Rmd`) each
  arm gets its own Weibull (log-shape, intercept) posterior and the effect is reported as S_T(t) − S_C(t); there is no
  shared-shape proportional-hazards coefficient. Worth a correction in the review table.

## What we use and why

Two methods, two packages: **psrwe `psrwe_powerp`** for binary/continuous (it is the method authors' code and shares the
PS / strata / budget machinery with B2 PSCL, which the platform already validated), and **beastt** for survival (the
only code with a survival PS-integrated power prior, and the only one with independent numerical tests — Stan reference
models in `tests/testthat/code_for_tte_tests_Stan.R` — which need Stan compilation, i.e. Rockfish). beastt is also run
on the binary example because it is a genuinely different estimator (IPW + robust mixture vs strata + budget).
psborrow2 needs CmdStan, so it is a cross-check for Rockfish or any computer with CmdStan (T3).

## Smoke test

```
cd borrowing-dashboard && Rscript codebase/methods/B1_ps_pp/smoke_test.R      # about 3 s on this Mac
```

Three parts, each checked against an independent computation (all passed, 2026-10-19, `smoke_result.json`):
1. psrwe_powerp, binary, `examples/datasets/synthetic_pscl_imbalanced_v1` (150 current, 300 external), 5 strata, A = 40,
   fixed a_s, 2 chains × 1000 iterations: stratum posterior means equal the conjugate closed form
   Beta(1 + a_s x0 + x1, 1 + a_s (n0 − x0) + n1 − x1) within 1.27 MCSE; p_control 0.4282 (closed form 0.4280).
2. beastt binary on the same data: the IPW Beta power prior equals an independent glm/odds-weight recomputation
   exactly; the robust-mixture posterior mean equals the closed-form mixture update (0.4349).
3. beastt Weibull on simulated survival data (75 + 75 current, 200 external, exponential times, censoring 18–30 months):
   Laplace mode within 6e-4 of an unpenalised weighted `survival::survreg` Weibull fit; posterior from the precompiled
   `weibullpost` model, 1 chain × 2000 iterations.

## Endpoint gaps

- **count:** no code (psrwe, beastt, psborrow2 have no Poisson PS route); no paper.
- **survival via psrwe:** none (psrwe's survival functions are B3, nonparametric). The survival PS-PP exists only as
  beastt (IPW, Weibull per arm) and psborrow2 (weights, CmdStan); the review's paper cell for B1-TTE is "P ✗" except
  Psioda et al. 2025.
- **continuous via psrwe:** checked in runs/1 and runs/4; fails when A > 0 and a stratum has a_s = 0 (runs/1).

## Validation runs

`runs/` (details in `runs/README.md`): psrwe_powerp equals its closed-form posteriors (binary and continuous), except
that the continuous model stops with an error when A > 0 and a stratum has a_s = 0 (prior SD 0 in `powerps.stan`);
beastt equals our closed forms and passes its own reference tests apart from 8 input checks that 0.0.3 lacks; Wang et
al. (2019) is reproduced in Scenario II but not in Scenario I (narrower intervals, larger no-stratification bias).

## TODOs

- T3 cross-check of the three routes on one dataset (psrwe vs beastt vs psborrow2 weighted fixed power prior), reported
  as a comparison of different methods, not an agreement test (psborrow2 needs CmdStan).
- Continuous psrwe route: decide how the platform avoids a_s = 0 in a stratum while A > 0 (runs/1), e.g. a lower
  `min_n0` or a flat prior for that stratum in our own wrapper.
- Wang et al. (2019) Scenario I: needs the paper's simulation PS model to tell whether the gap is ours or the paper's.
- Decide whether `prior_type = "random"` (a_s from a Dirichlet(r_s) on the budget split) is in scope.
- Register: `PS_PP` is `deferred`; an engine adapter would mirror `16_engine_pscl.R`.
