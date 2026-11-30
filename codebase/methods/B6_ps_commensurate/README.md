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
cd borrowing-dashboard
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

## Validation runs (2026-11-23, Sijia; details in runs/README.md and runs/<k>/CHECK.md)

Verdicts count every rule of each run's expected.json (actual.json `verdict`, `pass`): runs/2, 5, 6 passed; runs/1, 3, 4
partly passed.

- runs/1 (partly passed, 10/12): psBayesborrow ↔ psborrow2 on the same data, all three endpoints. Given the same matched
  data the two packages fit the same likelihood (only the control intercepts are linked, covariate coefficients
  shared); they differ in the scale of the borrowing prior (SD vs precision) and in how PS enters. Aligned by importance
  reweighting (half-Cauchy(1) on σ → Gamma(0.5, b) on 1/σ²): within 2 MCSE for continuous and survival and for binary
  at b = 2; binary at b = 0.125 is 2.05 (mean) and 2.36 (SD) MCSE apart, limit 2. On a repeat with fresh seeds the
  binary comparisons are within 2 MCSE (psBayesborrow's two runs differ by 2.36 of its own MCSE).
- runs/2 (passed, 6/6): noborrow / fullborrow within 0.1 MLE-SE of glm / lm / survreg (binary, continuous, survival).
- runs/3 (partly passed, 4/6): τ → large matches the separate-intercept MLE for continuous and survival, binary 0.106
  MLE-SE (limit 0.1); τ → 0 cannot be sampled reliably (7–31 % divergent draws, n_eff down to 33, continuous 3.72 MC SE
  from fullborrow, limit 2): psBayesborrow's centred parametrisation, no adapt_delta.
- runs/4 (partly passed, 38/40): 8 drift scenarios × 500 replicates (Cannon): both commensurate priors lie between the
  fences in 16/16 cells; noborrow's type I error is 0.042 and 0.044 in scenarios 1 and 4, above 0.025 + 0.014;
  half-normal(0.5) type I error 0.060 under adverse drift; divergent transitions in 96–100 % of borrowing fits.
- runs/5 (passed, 99/99): psborrow2's PS-weighting vignette (IPTW weights, exponential and Weibull PH) reproduced, every
  printed number.
- runs/6 (passed, 8/8): psborrow2's PS-weighting route on the smoke-test data (binary, survival): weighted fences on
  weighted maximum likelihood, commensurate fits between them.

CmdStan 2.36.0 runs in Claude's cloud workspace and on Cannon, so psborrow2 is no longer Rockfish-only.

## TODOs

- Platform engine: decide the four points in `ENGINE_PROPOSAL.md` (sampler, PS route, reported quantities, defaults).
  A binary prototype is in `code/` (own Stan program with τ integrated out: matches psborrow2 within 2 MCSE in 4
  settings, 0 divergent transitions); report divergences and R-hat in every fit.
- Update `methods.yaml` PS_COMMENSURATE (endpoints, engines) once an engine exists.
