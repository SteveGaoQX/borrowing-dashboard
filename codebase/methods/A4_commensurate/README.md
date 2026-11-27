# A4 — Commensurate prior

The commensurate prior (Hobbs et al. 2011, 2012) gives a current-trial parameter a normal prior centred on its
historical counterpart; the spread of that prior (the commensurability parameter τ) is itself estimated, so the
current data pull away from the historical data when the two disagree. The platform uses the psborrow2 form: one
scalar precision τ ties the current-control log-odds to the pooled external-control log-odds, and the treatment
effect is never borrowed. Four packages implement four different definitions of "commensurate" (table below), so
results from different packages are comparisons of different methods unless the one alignable configuration is used.

## Candidate code

| name | kind | version | URL (checked with `curl -sI`, 2026-10-19) | endpoints covered | snapshot |
|---|---|---|---|---|---|
| psborrow2 (Genentech) | cran | 0.0.5.1 (snapshot = CRAN) | https://github.com/Genentech/psborrow2 (200) | binary (logistic), continuous (normal), survival (Exp, Weibull PH, PWE); no count | `codebase/packages/psborrow2` |
| hdbayes (Alt et al.) | cran | 0.2.0 (snapshot) | https://github.com/ethan-alt/hdbayes (200) | binary, continuous, count (GLM); survival PWE, AFT, cure-PWE | `codebase/packages/hdbayes` |
| psBayesborrow (Yamaguchi et al.) | cran | 1.1.0 (installed = snapshot) | https://cran.r-project.org/package=psBayesborrow (200), mirror https://github.com/cran/psBayesborrow (200) | binary, continuous, Weibull PH | `codebase/packages/psBayesborrow` |
| **platform engine (in-house)** | in-house | `engines/inst/stan/commensurate_logit.stan` + `engines/R/19_engine_commensurate.R` (register COMMENSURATE v1.0) | — | binary | `engines/` |

Other code, not in the top three: BayesFBHborrow (AstraZeneca; commensurate-type prior on piecewise baseline
log-hazards with RJMCMC split points; CRAN, installed 2.0.19, snapshot 2.0.14 — **versions differ**;
`codebase/packages/BayesFBHborrow`); Murray/Hobbs/Carlin JAGS archives for the survival versions
(`spbayesmodel.zip`, `gmcpriors_simulation.zip` on http://www.counterpointstat.com (200); **not saved**).

### Four definitions (review table row A4; confirmed from the Stan files)

| implementation | what τ shrinks | τ is a | prior on τ | historical studies |
|---|---|---|---|---|
| in-house engine = psborrow2 | current vs external control intercept only; treatment effect unborrowed | precision (`alpha_c ~ N(alpha_ext, 1/sqrt(tau))`) | Gamma(shape, rate) (engine default 0.001, 0.001; psborrow2 has no default, its vignettes use gamma(0.001, 0.001) or gamma(0.01, 0.01)) | pooled into one external cohort |
| hdbayes `glm.commensurate` | every regression coefficient (one τ_j each); for PWE the interval hazards stay independent | precision | spike-and-slab of two half-normals (p.spike 0.1, spike N+(200, 0.1), slab N+(0, 5)) | all historical data sets share one coefficient vector `beta0` (pooled; dispersion per data set; `src/stan/glm_commensurate.stan`) |
| psBayesborrow `commensurate.bin` | current vs external control intercept (`gammaCC ~ N(gammaEC, tau)`, `inst/stan/BinNormal.stan`) | **standard deviation** — larger τ = less borrowing | half-normal or half-Cauchy with user scale | pooled |
| Murray et al. 2014/2015 | coefficients and a random-walk-smoothed baseline hazard | precision | see papers | — |

Only one configuration cross-validates (review §T3-1): binary, one historical data set, intercept-only,
hdbayes with `p.spike = 0` and a half-normal precision prior versus psborrow2 with `prior_half_normal`.

## Which one we use, and why

**Primary engine: our own Stan program** (`engines/inst/stan/commensurate_logit.stan`, psborrow2 formulation,
non-centred parameterisation) run through rstan. **Cross-check: psborrow2** (CmdStan) on Rockfish — 27/27 assertions
in `engines/tests/testthat/test-commensurate.R`, Rockfish job 32154842, 2026-10-18 (register validation_evidence).
psBayesborrow and hdbayes implement *different* definitions (τ as an SD; per-coefficient spike-and-slab) and are not
substitutes for the engine.

**The smoke test on this Mac runs psBayesborrow, not the primary engine.** rstan cannot compile the engine's Stan
program here (machine rule; `test-commensurate.R` is skipped when `DYNBORROW_LOCAL_STAN` is unset), and psborrow2 /
hdbayes need CmdStan. psBayesborrow is a CRAN binary with precompiled Stan models, so it is the only commensurate
code that runs here. Its numbers are the **psBayesborrow definition** (τ = SD, half-normal / half-Cauchy prior,
improper flat priors on the log-odds and log-OR).

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A4_commensurate/smoke_test.R      # ~5 s; writes smoke_result.json
```

Example: historical 20/80, 15/60, 25/90 pooled to 60/230 external controls; current control 13/30, treatment 18/30;
2 chains × 2000 iterations (1000 warmup), seed 20261019. Result on StevedeMBP, 2026-10-19 (psBayesborrow 1.1.0):

| configuration | posterior mean log-OR | posterior mean p_c | closed-form anchor for p_c |
|---|---|---|---|
| no borrowing | 0.695 | 0.435 | 13/30 = 0.433 (flat logit prior = Haldane Beta(0,0) → Beta(13, 17)) |
| full borrowing | 1.363 | 0.280 | 73/260 = 0.281 |
| commensurate, τ ~ HalfNormal(0, 0.5) | 1.008 | 0.359 | — |
| commensurate, τ ~ HalfCauchy(0, 0.5) | 0.985 | 0.364 | — |

Findings from running it:
- `commensurate.bin(y ~ 1, ...)` fails with "incorrect number of dimensions": with no covariates
  `data.out[, c("y", cov.lab)]` drops to a vector (`R/commensurate.bin.R`). The smoke test adds a balanced dummy
  covariate (sums to zero in every arm × outcome cell, so its MLE coefficient is exactly 0; posterior mean −0.001).
- 94/2000 and 71/2000 post-warmup draws were **divergent** (half-normal and half-Cauchy). The package uses the centred
  form `gammaCC ~ normal(gammaEC, tau)` and does not expose `adapt_delta`; this is the funnel the in-house engine
  removes with its non-centred parameterisation. Max R-hat 1.006.

## Endpoint gaps

| endpoint | platform engine | other code | gap |
|---|---|---|---|
| binary | ✓ (in-house + psborrow2 cross-check) | hdbayes, psBayesborrow | none (definitions differ) |
| continuous | ✓ (2026-10-27) | platform engine (quadrature over tau, or Stan); psborrow2 (normal) is its cross-check; hdbayes, psBayesborrow (other definitions) | none |
| count | ✗ | hdbayes only (different definition) | no psborrow2-type code |
| survival | ✗ | psborrow2 (Exp, WeibPH, PWE), hdbayes (PWE, AFT, cure), psBayesborrow (WeibPH), BayesFBHborrow (PWE), Murray JAGS (not saved) | development-mode prototype `COMMENSURATE_SURV` (numerics checked, review 2026-11-27); model choices open, see status.json |

## TODO

- [ ] T3-1 alignment run on Rockfish: hdbayes `glm.commensurate(p.spike = 0, ...)` vs psborrow2 `prior_half_normal`,
      binary, one historical data set, intercept-only; agreement within MCSE (see `runs/README.md` run 3).
- [x] Continuous (2026-10-27): in-house engine, tau integrated numerically by default, Stan program as a second engine; psborrow2 normal outcome as the cross-check.
- [ ] Decide how survival is served: extend the in-house program, or call psborrow2.
- [ ] Write the τ-conversion note for the platform (precision vs SD; a half-normal on the SD is not a Gamma on the
      precision), so that a user-supplied τ prior is never passed across packages unchanged.
- [ ] Download the counterpointstat JAGS archives (Murray 2014/2015), snapshot via `scripts/vendor_packages.py`.
- [ ] Re-vendor BayesFBHborrow (CRAN 2.0.19 installed vs 2.0.14 snapshot) and read its source (review table: *web* only).

## Survival prototype (in progress, development mode)

`engines/R/31_engine_commensurate_survival.R` and `engines/inst/stan/commensurate_survival.stan` implement an in-house PWE proportional-hazards prototype. Historical control studies are pooled; interval-specific historical log hazards have independent Normal(log(0.1), 2) priors in the chosen time unit. Current-control log hazards are centered on historical values with one shared precision tau (default Gamma(2, 2), shape/rate). A single treatment log HR has the estimand normal prior. Prespecified intervals, independent censoring and no covariates are assumed. These priors are provisional and require sensitivity assessment.

Posterior draws from the same PH model supply control/treatment survival, RMST and log HR. No independent Gamma treatment prior is used in this model. The engine is registered separately as COMMENSURATE_SURV with validation_pending status; existing COMMENSURATE binary/continuous readiness is unchanged. `engines/tests/testthat/test-survival-commensurate.R` checks input preparation and paired hazards and includes an independent fixed-tau integration comparison that needs a working Stan toolchain. On 2026-11-23, after a process-local Windows compiler configuration enabled C++17 and big-object support, the fixed-tau one-interval sampling check passed against independent adaptive integration (see runs/README.md). A matched three-interval psborrow2 0.0.5.1 / CmdStan 2.40.0 comparison with random tau and treatment data passed on the recorded setup, with an explicit indicator inversion for the package snapshot PWE mapping; see runs/README.md. Broader sampling scenarios remain incomplete.
