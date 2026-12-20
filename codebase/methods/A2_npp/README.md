# A2 — Normalized power prior (random a0)

Register id: `NPP` (status `ready`, binary, continuous and survival) in `src/dynborrow/register/methods.yaml`.
Review row A2 of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [4] Duan et al. 2006, [5] Neuenschwander
et al. 2009, [6] Carvalho & Ibrahim 2021; NAPP in [2]).

**Method.** a0 becomes a parameter with its own prior (usually Beta), and the conditional power prior is divided by its
normalizing constant C(a0) = ∫ L(θ | D0)^a0 π0(θ) dθ so that the joint prior is proper and a0 is learned from the
agreement between current and historical data. For a binary rate with a Beta initial prior C(a0) is a Beta function,
so the a0 posterior is a one-dimensional density that can be integrated exactly by quadrature.

## Candidate code (up to three)

| # | Name | Kind | Version (snapshot / CRAN now / loaded here) | URL (checked 2026-10-19) | Endpoints | Snapshot |
|---|---|---|---|---|---|---|
| 1 | NPP (`BerNPP_MCMC`, `NormalNPP_MCMC`, `PoissonNPP_MCMC`, `MultinomialNPP_MCMC`, `LMNPP_MCMC`, multi-study `*MNPP_*`) | cran (pure R) | 0.7.0 / 0.7.0 / 0.7.0 (engines renv) | https://cran.r-project.org/package=NPP (200) · mirror https://github.com/cran/NPP (200) | binary, continuous (+ linear regression), count (+ multinomial); no survival | `codebase/packages/NPP` |
| 2 | BayesPPD (`two.grp.random.a0`, `glm.random.a0`) | cran (Ibrahim group; Rcpp) | 1.1.3 / 1.1.3 / 1.1.3 (engines renv) | https://cran.r-project.org/package=BayesPPD (200) | binary, continuous, count | `codebase/packages/BayesPPD` |
| 3 | hdbayes (`glm.npp` + `glm.npp.lognc`, `lm.npp`, `glm.napp`, `pwe.npp`, `aft.npp`, `curepwe.npp`) | cran (CmdStan) | 0.2.0 / 0.2.0 / not installable here | https://github.com/ethan-alt/hdbayes (200) | binary, continuous, count, survival (PWE, AFT, cure) | `codebase/packages/hdbayes` |

Other code (snapshotted): BayesPPDSurv 1.0.5 loaded (snapshot 1.0.4) `phm.random.a0` — a two-stage multivariate-normal
mixture **approximation**, not the NPP posterior (review trap list); npowerPrioR 0.0.0.9000
(https://github.com/maxbiostat/npowerPrioR, 200; Carvalho & Ibrahim's normalizing-constant estimation; installed as pure R
but every use compiles Stan models — not runnable on this Mac); propriety_power_priors
(https://github.com/maxbiostat/propriety_power_priors, 200; the paper's scripts). `PowerPriorEAP_Polak` was examined
and is a propensity-score-weighted NPP (Group B), not A2 — see `../A1_pp_fixed/README.md`.

The three implementations compute C(a0) three different ways: NPP analytic (all four endpoint functions; the hdbayes
paper's statement that NPP uses a Laplace approximation is wrong per the review), BayesPPD analytic in the two-group functions (`src/PP_random.cpp` lines 105–124 use `R::lbeta` / `lgamma`)
but the PWK estimator plus a fitted polynomial surface in `glm.random.a0`, hdbayes bridge sampling on an a0 grid with interpolation. Their accuracy has never been
compared (T2 / configuration C5).

## What we use and why

**Primary: the in-house quadrature engine** `engines/R/11_engine_npp.R::engine_npp_quadrature` (borrowengines 0.1.0):
common a0 across historical studies, a0 ~ Beta(c, d), analytic log C(a0) = lbeta, two-pass grid on logit(a0) with 2001
points per pass (a midpoint grid in a0 until 2026-10-27, which forced borrowing when a very large history conflicts).
It is deterministic and exact up to the grid. Cross-check packages: **NPP::BerNPP_MCMC** (analytic constant; best
external reference) and **BayesPPD::two.grp.random.a0** (slice sampler), via `engines/R/13_engine_npp_pkg.R` and
`12_engine_bayesppd.R`. Formulation differences the engines label: BayesPPD gives each historical study its own
independent a0; NPP takes one historical dataset, so several studies are pooled.

**Continuous (NPP 2.0): hdbayes `lm.npp`** through `engines/R/35_engine_power_prior_hdbayes.R` (Steve, 2026-12-20): the
normal linear model with one variance for all patients, estimated, an independent a0_h ~ Beta(a, b) per historical study,
the exact normalizing constant, and the participant-level covariates when the data have them
(docs/design/POWER_PRIOR_HDBAYES.md). Because the variance is shared, a0 also falls when the external sds differ from
the current ones. The quadrature engine with the arm sds known (`engine_npp_quadrature_normal`) is kept as the
continuous reference for tests and benchmarks. Binary stays on quadrature.

## Smoke test

### Survival: hdbayes pwe.npp (NPP 2.0, 2026-12-20)

The survival default is hdbayes 0.2.0 `pwe.npp`
([engine](../../../engines/R/35_engine_power_prior_survival.R)): the proportional-hazards piecewise-exponential model,
baseline hazards shared by the current and external controls with hdbayes' half-normal(0, 10) initial prior, the log HR
as the treatment coefficient (the plan's log HR prior), covariates from participant-level records when every external
study has them, one a0 ~ Beta(c, d) for all external studies, and log C(a0) from `pwe.npp.lognc` (bridge sampling) on an
a0 grid, kept for reuse with the same external data; the grid is refined where the a0 posterior sits when it does not
resolve it (a precise, conflicting history), checked against numerical integration. RMST, survival at t* and the log HR come from one fit, so log_hr is
available. With summary-only data each arm and external study becomes whole pseudo-patients with exactly its events and
exposure per interval (same likelihood). Tests: `engines/tests/testthat/test-survival-power-prior-hdbayes.R`. Comparison
with the previous engine below: `../A1_pp_fixed/runs/survival_hdbayes/` and docs/design/SURVIVAL_ENDPOINT.md.

### Previous survival engine (2026-11-06; engine `quadrature`, kept as a reference)

The dedicated [survival engine](../../../engines/R/28_engine_npp_survival.R) uses
piecewise-exponential hazards on the dataset's time breaks, proper independent
Gamma(shape, rate) initial priors, independent censoring, and one random a0 shared
across all intervals and historical studies. Conditional on a0, the control hazard
in interval k has prior Gamma(shape + a0 * historical_events_k,
rate + a0 * historical_exposure_k). Current control events and exposure update
these parameters. The normalizing constant is analytic; the marginal posterior
of a0 uses the same two-pass logit quadrature as binary and continuous A2.

One a0 draw is shared by all hazards in each posterior draw, preserving their
marginal dependence. Treatment hazards use current treatment data only. Outputs
include survival curves, survival at t*, RMST and RMST difference. **log_hr is not
supported** in this first version and is refused both by Python gates and R.
There are no covariates or correlated baseline-hazard priors.

Survival ENE and prior-predictive comparison metrics use the Gamma prior at the
posterior mean of a0, explicitly labelled as a plug-in approximation. Survival
and RMST inference integrates over a0; it does not use that plug-in prior.

Dedicated validation: [R tests](../../../engines/tests/testthat/test-survival-npp.R)
and [Python end-to-end tests](../../../tests/test_survival_npp.py). These check
adaptive integration references, normalization from its definition, borrowing
limits, conflict, multiple histories, zero-event/exposure intervals, grid
refinement and output contracts. The binary smoke script below is unchanged.

From the repository root, with R/testthat and the Python project dependencies installed:

```sh
Rscript -e "testthat::test_dir('engines/tests/testthat', filter='^survival-npp$', stop_on_failure=TRUE)"
python -m pytest tests/test_survival_npp.py -q
```

On systems where R is not on PATH, add its bin directory before running the Python
end-to-end test. If using an R library outside the default paths, set R_LIBS_USER.
The existing survival and binary NPP R regression suites can be included with
`filter='^(survival|survival-npp|npp-quadrature)$'`.

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard && Rscript codebase/methods/A2_npp/smoke_test.R
```

Historical 20/80, current control 13/30, treatment 18/30, Beta(1, 1) initial prior, a0 ~ Beta(1, 1). Last result
(2026-10-19, this Mac): status `ok`; quadrature E[a0 | D] = 0.4353 (median 0.3986), E[p_c | D] = 0.3516, 95% CrI
(0.2329, 0.5143); an independent `integrate()` of the analytic a0 posterior agrees to 1.5e-7; NPP 0.7.0 (0.4374, 0.3502)
and BayesPPD 1.1.3 (0.4265, 0.3500) short chains (2000 draws after 500 burn-in) are within the smoke bounds
(0.02 on p_c, 0.06 on a0). hdbayes block skipped here (Rockfish). Runtime under 1 s.

## Endpoint gaps

| Endpoint | Platform engine | Code that exists | Gap |
|---|---|---|---|
| binary | ready (quadrature + NPP + BayesPPD) | NPP, BayesPPD, hdbayes, npowerPrioR | none |
| continuous | hdbayes `lm.npp` (one shared variance estimated, one a0 per study, covariates; test-power-prior-hdbayes.R); reference `engine_npp_quadrature_normal` (arm sds known, closed-form C(a0)), equal to numerical integration of the definition | NPP (`NormalNPP_MCMC`), BayesPPD, hdbayes `lm.npp` / `glm.npp` | none |
| count | none | NPP `PoissonNPP_MCMC` (analytic constant), BayesPPD, hdbayes | engine (Poisson-Gamma constant is analytic) |
| survival | hdbayes `pwe.npp` (NPP 2.0, 2026-12-20; PH, log HR, covariates from records); the previous Gamma-PWE quadrature engine stays as engine `quadrature` (survival/RMST only) | hdbayes `pwe.npp`, `aft.npp` (non-PH), `curepwe.npp` (CmdStan); BayesPPDSurv `phm.random.a0` (approximation only) | per-study a0 (hdbayes stacks the external studies); BayesPPDSurv not done (its normalized version does not share the baseline) |

## TODOs

- T2 configuration C5: Bernoulli NPP log C(a0) accuracy — NPP analytic vs hdbayes bridge sampling vs BayesPPD (PWK in `glm.random.a0`) vs
  npowerPrioR (the last two need Stan/Rockfish for npowerPrioR and hdbayes).
- C6 / C7: hdbayes `lm.npp` vs `glm.npp`, and hdbayes `lm.npp` vs NPP `LMNPP_MCMC` (Rockfish).
- Multi-study formulations: common a0 (engine) vs independent a0 per study (BayesPPD, NPP `BerMNPP_MCMC1/2`) — document
  which estimand the dashboard exposes.
- Run the hdbayes block of `smoke_test.R` on Rockfish.
- Count engine (continuous done 2026-10-27).
