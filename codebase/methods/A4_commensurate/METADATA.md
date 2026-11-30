# A4 Commensurate prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

A hierarchical prior that links a current-trial parameter θ to its historical counterpart θ₀ by
θ | θ₀, τ ~ N(θ₀, 1/τ), with the commensurability parameter τ given a hyperprior and estimated jointly with
everything else (Hobbs, Carlin, Mandrekar & Sargent 2011; Hobbs, Sargent & Carlin 2012). If the current and
historical data agree, the posterior of τ is large (precision form) and the current estimate is pulled towards the
historical one; if they disagree, τ is small and borrowing is withdrawn. Unlike a power prior, the amount of
borrowing is not a fixed weight but a posterior quantity.

The platform version (register `COMMENSURATE`, psborrow2 formulation) is a logistic model with separate control
log-odds for the pooled external controls (α_ext) and the current trial (α_c), an unborrowed log-OR β, and
α_c ~ N(α_ext, 1/τ), τ ~ Gamma(a, b).

## When to use it

- One external / historical control cohort (or several that can reasonably be pooled), binary endpoint, and the
  goal is to augment the current control arm with data-driven discounting.
- When a single weight in [0, 1] is not required: the output is a posterior for τ and for the logit gap α_c − α_ext,
  not a mixture weight. The platform engine reports a plug-in prior ESS beside them (the effective prior
  N(m_e, 1 / E[1 / (v_e + 1/τ) | data]) of the control log-odds, as the share of the external controls' precision it keeps
  times their number).
- With **several** historical studies whose between-study heterogeneity matters, prefer MAP / robust MAP (A5) or
  BHM / EXNEX (A7): pooling them into one cohort, as psborrow2 and the platform engine do, ignores that heterogeneity.

## Edge cases and failure modes

- **τ is weakly identified.** With one external cohort, the data inform τ through a single difference
  α_c − α_ext. Its posterior is therefore driven largely by the hyperprior; the vague Gamma(0.001, 0.001) on the
  precision puts mass at both extremes (near-zero and very large τ), so results can be prior-sensitive. Report a
  sensitivity analysis over the τ prior (register `support_boundaries`).
- **Prior-data conflict.** Borrowing is withdrawn gradually, not switched off: in the engine tests p_c stays below
  0.5 under 30% vs 70% conflict (test-commensurate.R), i.e. some pull towards the external rate remains. How fast it
  is withdrawn is set by the τ hyperprior — a design choice to prespecify.
- **Sampling geometry.** The centred form α_c ~ N(α_ext, 1/√τ) creates a funnel between τ and α_c. The psBayesborrow
  smoke run (centred) had 94/2000 and 71/2000 divergent transitions; the platform engine uses the non-centred form
  and keeps divergences at ≤ 0.1 % on its test data. Always check R-hat and divergences.
- **Definitions are not interchangeable.** τ is a precision in psborrow2 / hdbayes / the engine but a standard
  deviation in psBayesborrow (larger = less borrowing); hdbayes puts one τ on every regression coefficient with a
  spike-and-slab prior. The "same τ prior" in two packages gives two different models.
- **Treatment effect is not borrowed** in the platform form; only the control baseline is.
- **Improper priors in psBayesborrow.** Its Stan files (e.g. `inst/stan/BinNormal.stan`) give no prior to the
  log-OR, the external log-odds or covariate coefficients (flat). Posteriors are proper here because the binomial
  likelihoods are informative, but sparse cells (0 or n events) can make them improper or unstable.
- **psBayesborrow needs ≥ 1 covariate** (`y ~ 1` errors); see README.

## Endpoints

Binary (engine, validated against psborrow2) and continuous (engine since 2026-10-27, arm sds known; tau integrated
numerically by default or sampled with Stan; checked against the exact matrix-form posterior and psborrow2's normal
outcome). Count and survival exist only in other packages with different definitions (README endpoint table); survival versions in the literature are Weibull (Hobbs 2012),
PWE (Hobbs 2013), Cox / PWE-mixture with a smoothed baseline (Murray 2014, 2015).

## References

Hobbs BP, Carlin BP, Mandrekar SJ, Sargent DJ (2011) Biometrics 67:1047–1056 · Hobbs BP, Sargent DJ, Carlin BP
(2012) Bayesian Analysis 7:639–674 · Hobbs BP, Carlin BP, Sargent DJ (2013) Clinical Trials 10:430–440 · Murray TA,
Hobbs BP, Lystig TC, Carlin BP (2014) Biometrics 70:185–191 · Murray TA, Hobbs BP, Carlin BP (2015) Annals of Applied
Statistics 9:1549–1570 · Viele K et al. (2014) Pharmaceutical Statistics 13:41–54 · Alt EM et al. (2026) hdbayes,
R Journal 18(1) · psborrow2 (Genentech, CRAN 0.0.5.1) · psBayesborrow (CRAN 1.1.0).

## Survival prototype (development mode)

The in-house COMMENSURATE_SURV extension uses prespecified piecewise-exponential intervals, pooled historical controls, independent normal historical log-hazard priors, one shared Gamma precision, and a proportional treatment log hazard ratio. Independent censoring and no covariates are assumed. It is validation-pending; see runs/6-10 for numerical evidence and limitations. The estimand Gamma hazard priors used by other survival methods are not used in this model.
