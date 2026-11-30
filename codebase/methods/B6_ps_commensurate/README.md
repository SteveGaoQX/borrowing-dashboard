# B6 — PS-adjusted commensurate prior

Two stages: (1) a propensity score for trial membership selects (matching) or reweights (weighting) external controls
so that their covariates resemble the trial; (2) a commensurate prior links the external controls' baseline to the
concurrent controls' through a normal distribution with spread τ, learned from the data. Similar baselines give strong
borrowing, dissimilar ones little. Output: posterior of the treatment effect (log-OR, mean difference or log-HR).

References: Lewis et al. 2019 (Stat Biopharm Res); Zhao, Hobbs et al. 2016; Wang, Suttner, Jemielita, Li 2022 (J
Biopharm Stat); Lin, Gamalo-Siebers, Tiwari 2018 (Pharm Stat); Hobbs et al. 2011/2012. Register: `PS_COMMENSURATE` in
`src/dynborrow/register/methods.yaml` (status `implementation_needed`, endpoints [binary]).

## Code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | psborrow2 (Genentech) | cran | 0.0.5.1 (commit ffc40c76) | https://github.com/Genentech/psborrow2 | binary, continuous, survival (Exp, Weibull PH, PWE) | `codebase/packages/psborrow2/` |
| 2 | psBayesborrow | cran | 1.1.0 | https://cran.r-project.org/package=psBayesborrow | binary, continuous, survival (Weibull PH) | `codebase/packages/psBayesborrow/` |
| 3 | BayesFBHborrow (AstraZeneca) | cran | 2.0.20 (snapshot 2.0.14) | https://cran.r-project.org/package=BayesFBHborrow | survival (PWE); no PS step | `codebase/packages/BayesFBHborrow/` |

- psborrow2 is the official route. It compiles Stan templates with CmdStan, which Steve's Mac does not have; it runs on
  Rockfish, Cannon and in Claude's cloud workspace (CmdStan 2.36.0).
- psBayesborrow ships its 12 Stan models precompiled, so it runs on the Mac; `smoke_test.R` uses it.
- They are different models. psborrow2: τ is a precision on the control-baseline difference, PS enters as a weight.
  psBayesborrow: τ is an SD (half-normal or half-Cauchy), PS enters by matching, covariate coefficients are shared
  across sources. runs/1 aligns them by reweighting the prior.
- BayesFBHborrow has no PS stage; listed as a survival alternative, not run.

## Smoke test

`Rscript codebase/methods/B6_ps_commensurate/smoke_test.R` (about 5 s). Trial 100 treated / 50 controls, 300 external
controls with shifted covariates, 50 matched by `psmatch()`, then `commensurate.bin()` and `commensurate.t2e()`. The
flat-prior noborrow / fullborrow fits are within 0.5 MLE-SE of glm (0.06 and 0.03). With 2 × 600 draws the commensurate
fits have divergent transitions (24 and 3 binary, 27 survival).

## Validation (runs/README.md)

runs/2, 5, 6 passed; runs/1, 3, 4 partly passed (actual.json `pass: false`):
- runs/1, 10/12: psBayesborrow and psborrow2 agree within 2 MCSE except binary at strong borrowing (z 2.05 / 2.36);
  every mean within 0.007.
- runs/3, 4/6: τ → large binary 0.106 MLE-SE (limit 0.1); τ → 0 continuous 3.72 MC SE (limit 2), 13–17 % divergent
  draws.
- runs/4, 38/40: both commensurate priors between the fences in all 8 drift scenarios; noborrow's own type I error
  0.042 / 0.044 (limit 0.039); half-normal(0.5) type I error 0.060 under adverse drift.

## Endpoint gaps

| endpoint | status |
|---|---|
| binary | covered (psborrow2 logistic; psBayesborrow `commensurate.bin`) |
| continuous | code covered; paper not verified (Lin 2018 is paywalled and is a PS-matching case study) |
| survival | covered (psborrow2 Exp / Weibull PH / PWE; psBayesborrow Weibull PH; BayesFBHborrow PWE) |
| count | no package |

## TODO

- Steve: the platform engine, four points in `ENGINE_PROPOSAL.md` (sampler, PS route, reported quantities, defaults).
  A binary prototype in `code/` integrates τ out and matches psborrow2 within 2 MCSE in 4 settings with 0 divergent
  transitions.
- Update `methods.yaml` PS_COMMENSURATE once an engine exists.
