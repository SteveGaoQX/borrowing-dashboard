# B6 — PS-adjusted commensurate prior

**Method.** Two stages: (1) use a propensity score for trial membership to select (matching) or reweight (weighting)
external controls so their covariates resemble the trial; (2) analyse with a commensurate prior, in which the external
controls' baseline parameter is linked to the concurrent controls' by a normal distribution whose spread
(the commensurability parameter τ) is learned from the data — similar baselines → strong borrowing, dissimilar → little.
Output is a Bayesian posterior for the treatment effect (log-OR, mean difference or log-HR) and a posterior-probability
decision.

References: Lewis et al. 2019 (Stat Biopharm Res); Zhao, Hobbs et al. 2016 (HSORM); Wang, Suttner, Jemielita, Li 2022
(J Biopharm Stat); Lin, Gamalo-Siebers, Tiwari 2018 (Pharm Stat, PS-matched augmented controls); Hobbs et al. 2011/2012
(commensurate priors). Review row B6. Register: `PS_COMMENSURATE` in `src/dynborrow/register/methods.yaml`
(status `implementation_needed`, endpoints [binary]) — the round-1 brief said B6 was not registered; it is, under that id.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | psborrow2 (Genentech) | cran | 0.0.5.1 (CRAN = snapshot; commit ffc40c76, 2026-05-18) | https://github.com/Genentech/psborrow2 · https://cran.r-project.org/package=psborrow2 | binary (logistic), continuous (normal), survival (Exp, Weibull PH, PWE); no count | `codebase/packages/psborrow2/` |
| 2 | psBayesborrow | cran | 1.1.0 (CRAN = snapshot = loaded) | https://cran.r-project.org/package=psBayesborrow · mirror https://github.com/cran/psBayesborrow | binary (logistic), continuous (normal), survival (Weibull PH) | `codebase/packages/psBayesborrow/` |
| 3 | BayesFBHborrow (AstraZeneca) | cran | CRAN 2.0.20; installed 2.0.19; snapshot 2.0.14 | https://cran.r-project.org/package=BayesFBHborrow · mirror https://github.com/cran/BayesFBHborrow | survival (PWE with RJMCMC split points, covariates); no PS step | `codebase/packages/BayesFBHborrow/` (2.0.14, two vignette .rda files > 1.5 MB excluded) |

All URLs return 200 (`curl -sI`, 2026-10-19).

## Which one we use and why

- **psborrow2 is the official route** (Genentech, maintained, PS matching/weighting vignettes, weights column passed to
  the outcome model, three survival likelihoods). It compiles its Stan templates with **CmdStan**, so it cannot run on
  this Mac: it is the **Rockfish** route (CmdStan 2.40 and psborrow2 0.0.5.1 are installed there per docs/TASKS.md 5b.2,
  and the A4 COMMENSURATE engine was cross-checked against it there).
- **psBayesborrow is the one that runs here**: the CRAN binary ships its 12 Stan models precompiled (rstan), so
  `psmatch()` + `commensurate.bin/.cont/.t2e()` run without compilation. It is what `smoke_test.R` exercises.
- **The two packages are different models**, not two implementations of one model: psborrow2 puts a prior on τ as a
  **precision** (roxygen example `prior_gamma(0.0001, 0.0001)`; half-normal also available) on the external-vs-internal **control baseline**
  difference and integrates PS through a weight column; psBayesborrow puts τ as a **standard deviation**
  (`gammaCC ~ normal(gammaEC, tau)`, τ ~ half-normal(0, s) or half-Cauchy(0, s)) and integrates PS by **matching**
  (a fixed number of external controls). Covariate coefficients β are shared across all sources in psBayesborrow
  (fully borrowed). Only a hand-aligned configuration (same data, matched priors after the precision ↔ SD transform)
  can cross-validate them — see runs/README.md.
- BayesFBHborrow is a commensurate-type prior on piecewise baseline log-hazards with covariates but no PS stage; it is
  listed as a survival alternative, not run in round 1.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B6_ps_commensurate/smoke_test.R      # ~5 s; writes smoke_result.json
```

Simulates a trial (100 treated, 50 controls) and an external pool of 300 controls with shifted covariates (three
covariates), binary and survival outcomes; `psmatch()` selects 50 external controls by optimal matching to the treated
arm; `commensurate.bin()` with no-borrow, full-borrow, half-normal(0.5) and half-Cauchy(2.0) priors on τ; then
`commensurate.t2e()`. Checks that the flat-prior no-borrow / full-borrow posteriors sit within 0.5 MLE-SE of the
corresponding `glm` fits (observed 0.06 and 0.03). Result on this Mac 2026-10-19: **ok**. Smoke-scale MCMC (2 × 600)
produced divergent transitions in the commensurate fits (24 and 3 binary, 27 survival) — expected for a
τ funnel at this length; production runs need longer chains / higher adapt_delta (not exposed by the package).

## Endpoint gaps

| endpoint | status |
|---|---|
| binary | covered (psborrow2 logistic; psBayesborrow `commensurate.bin`) |
| continuous | code covered (both packages); paper side ◐ (Lin 2018 is a PS-matching case study, endpoint unverified, paywalled) |
| survival | covered: psborrow2 Exp / Weibull PH / PWE (Rockfish), psBayesborrow Weibull PH (here), BayesFBHborrow PWE |
| count | none in any package |

## TODOs

- Run psborrow2's PS-weighting route (`create_data_matrix(..., weight_var =)` + `borrowing_hierarchical_commensurate`)
  on Rockfish on the smoke-test data; write a second smoke script or extend this one behind a CmdStan check.
- Build the one aligned configuration psBayesborrow ↔ psborrow2 (binary, intercept-only covariates or identical
  covariates, half-normal on τ with the SD ↔ precision transform made explicit) and compare within MCSE.
- Reconcile with the A4 COMMENSURATE engine (rstan, τ as precision on the control baseline) — B6 = A4 + PS stage?
- Update `methods.yaml` PS_COMMENSURATE (endpoints, engines) once an engine exists.
