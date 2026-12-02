# B8 — MEM + BART: hyperparameters

Sources: Boatman, Vock & Koopmeiners (2021), Stat Med 40(24):5115–5130; borrowr 0.2.0 source (`pate()`, `bart()`,
`wbart()`, `make_prior_trees()`).

## exch_prob: (a) and (b)

- Paper: not fixed. Pr(Z = 1) = 1/2 and (1/2)^r (r = number of predictors) in the first simulation (p. 5122), 1/r and
  (1/2)^(r²) in the second, where (1/2)^r "discouraged borrowing too strongly" (p. 5124), (1/2)^r with r = 39 in the
  example (p. 5127). Package default 1/2.
- Effect: bias and RMSE under drift are "higher using model priors that do not discourage borrowing" (pp. 5124–5125);
  no type I error or power reported.
- Range: {0.03, 0.1, 0.2, 0.5} (for our r = 5: (1/2)^r, 0.1, 1/r, 1/2).

## model_prior: (a) and (b)

"power" = (1/2)^(p+1), "powerlog" = 1/(p + 1) (`pate()`), the paper's r rules; both override exch_prob. Same knob, so
fix "none".

## BART priors: modelling choice

- `bart()` uses ntree in the leaf prior and the prior trees, but does not pass it to `wbart()`, so the posterior always
  has 200 trees. Only ntree = 200 keeps the two parts the same model.
- Marginal-likelihood part: ν = 3, sigquant 0.9, base 0.95, power 2 hard-coded (`bart()`, `make_prior_trees()`);
  `wbart()` defaults are the same. They agree only at the defaults.
- Paper: "the default hyperparameters m = 200 and ν = 3" (p. 5122).

## nprior: (c)

Prior-tree draws for the marginal likelihood; 100 as in the paper (p. 5122). Fix after a stability check.

**Conclusion:** tune exch_prob only (one value for all sources); fix model_prior "none", ntree 200, BART defaults.

## Reference

Chosen implementation: `borrowr::pate(formula, estimator, data, src_var, primary_source, exch_prob, trt_var,
compliance_var, ndpost = 1000, model_prior = c("none", "power", "powerlog"), ...)`, borrowr 0.2.0. Arguments in
`...` go to borrowr's internal `bart()` / `wbart()` (a modified copy of `BART::wbart`).

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `formula` | outcome ~ treatment + confounders. BART: list the variables only; BLM: the user must specify the functional form (interactions, squares) | — | all confounders of treatment and of source membership, plus prognostic covariates | always study-specific; BLM is misspecified if the form is wrong |
| `estimator` | `"BART"` or `"bayesian_lm"` | `"BART"` (first in the vector) | BART unless the linear form is trusted; BLM fails with controls-only supplemental sources | — |
| `src_var`, `primary_source` | source column and the level that defines the target population | — | primary = current trial | — |
| `trt_var` | 0/1 treatment column | — | — | — |
| `compliance_var` | optional compliance indicator (adjusts for non-compliance) | none | — | per-protocol-type analyses |
| `exch_prob` | prior probability that each supplemental source is exchangeable with the primary; one value per source, in `levels(factor(src))` order without the primary | 0.5 each | pre-specify; lower values protect against drift, higher values borrow more; calibrate by simulation over a drift range | when sources differ in prior credibility |
| `model_prior` | `"none"` uses `exch_prob`; `"power"` sets exch_prob = (1/2)^(p+1), `"powerlog"` (1/2)^log2(p+1), p = number of model columns (overrides `exch_prob`) | `"none"` | `?pate` refers to Boatman et al. for the rationale (not checked in the paper this round); both shrink the prior exchangeability probability as the model grows | when many covariates make full exchangeability implausible |
| `ndpost` | posterior draws of the PATE per MEM | 1000 | ≥ 1000 for reporting | — |
| `ntree` (via `...`) | number of trees in BART | 200 | default; fewer trees run faster but fit less flexibly | smoke tests only |
| `nprior` (via `...`) | prior-tree draws for the BART marginal-likelihood estimate | 100 | larger reduces MC error in MEM probabilities | if MEM probabilities are not near 0/1, increase and check stability across seeds |
| `nskip` (via `...`) | BART burn-in | 100 (borrowr `wbart()` default) | — | convergence concerns |
| BART prior on leaves | N(0, γσ²) with γ = 1/(16·ntree·σ̂²) (package-fixed) | fixed | — | not exposed |
| BLM prior | β ~ N(0, 100·I), σ² ~ IG(0.1, 0.1) per the manual (code centres the intercept prior at mean(Y)) | fixed | — | not exposed |
| seed | `set.seed()` before `pate()` (R RNG) | none | always fix | — |

## Settings used in `smoke_test.R` (2026-10-19)

- Data: seed 20261019; primary n = 120 (trt alternating 0/1), `ec_ok` n = 150 and `ec_bad` n = 150 (trt = 0, X1 mean
  0.3, X2 prevalence 0.5; `ec_bad` outcome +1.5); y = 1 + x1 + 0.5·x1² + 0.5·x2 − 0.5·x3 + trt + N(0, 1).
- `pate(y ~ trt + x1 + x2 + x3, estimator = "BART", src_var = "src", primary_source = "primary", trt_var = "trt",
  exch_prob = c(0.5, 0.5), ndpost = 400, ntree = 50, nskip = 200, nprior = 50)` — reduced from the defaults for speed.
- BLM attempted with `y ~ trt + x1 + I(x1^2) + x2 + x3`, `ndpost = 2000` → error recorded (controls-only sources).
- Result: PATE posterior mean 0.924, 95% interval [0.640, 1.203]; MEM probabilities ≈ (0, 0, 1, 0) for
  (both exchangeable, only ec_bad, only ec_ok, neither).
