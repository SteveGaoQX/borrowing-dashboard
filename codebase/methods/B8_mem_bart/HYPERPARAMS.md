# B8 — MEM + BART: hyperparameters

DRAFT — not yet reviewed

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
| `nprior` (via `...`) | prior-tree draws for the BART marginal-likelihood estimate | 100 | larger reduces MC error in MEM probabilities: with an intermediate source the SD of P(exchangeable) between seeds is 0.18 at 100 and 0.11 at 400 (runs/3) | if MEM probabilities are not near 0/1, increase and check stability across seeds |
| `nskip` (via `...`) | BART burn-in | 100 (borrowr `wbart()` default) | — | convergence concerns |
| BART prior on leaves | N(0, γσ²) with γ = 1/(16·ntree·σ̂²) (package-fixed) | fixed | — | not exposed |
| BLM prior | per source or pooled set: β \| σ² ~ N((mean y, 0, …), σ² n (X'X)⁻¹); σ² ~ inverse gamma with mean s² (least-squares residual variance) and SD √2 s⁴, i.e. b = s² + 1/(2s²), a = 2 + 1/(2s⁴) (`R/bayes_lm.R`; the manual's N(0, 100 I), IG(0.1, 0.1) is not what the code does; runs/1 reproduces the code's version exactly). Its tightness depends on the units of y. The paper uses a = 2.5, b = 1.5 s² (SD √2 s², unit-free); the platform keeps the package's version (Steve, 2026-12-20) | fixed | — | not exposed |
| seed | `set.seed()` before `pate()` (R RNG) | none | always fix | — |

## Settings used in `smoke_test.R` (2026-10-19)

- Data: seed 20261019; primary n = 120 (trt alternating 0/1), `ec_ok` n = 150 and `ec_bad` n = 150 (trt = 0, X1 mean
  0.3, X2 prevalence 0.5; `ec_bad` outcome +1.5); y = 1 + x1 + 0.5·x1² + 0.5·x2 − 0.5·x3 + trt + N(0, 1).
- `pate(y ~ trt + x1 + x2 + x3, estimator = "BART", src_var = "src", primary_source = "primary", trt_var = "trt",
  exch_prob = c(0.5, 0.5), ndpost = 400, ntree = 50, nskip = 200, nprior = 50)` — reduced from the defaults for speed.
- BLM attempted with `y ~ trt + x1 + I(x1^2) + x2 + x3`, `ndpost = 2000` → error recorded (controls-only sources).
- Result: PATE posterior mean 0.924, 95% interval [0.640, 1.203]; MEM probabilities ≈ (0, 0, 1, 0) for
  (both exchangeable, only ec_bad, only ec_ok, neither).
