# A6 EB-rMAP — hyperparameters (EBrmap 1.0)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | argument | meaning | default | how to choose | when to change |
|---|---|---|---|---|---|
| MAP prior | `map_obj` | RBesT mixture approximating the MAP prior; carries all gMAP hyperparameters (τ prior, intercept prior, MCMC) | none (required) | As in A5. Paper binary simulation: τ ~ HalfNormal(1), μ ~ N(0, 2²) (MDS-1 adapter quoting paper §3.2) | Few studies → τ-prior sensitivity |
| vague prior | `vague_prior` | robust component; must be the same family as `map_obj` | none | Binary: Beta(1,1) (paper §3.2). Normal: `mixnorm` at a neutral mean with unit-information SD. Gamma: mean from the MAP median (paper §3.3) — **use rate = 1** or the gamma branch builds a different component | Endpoint-specific |
| γ | `ppp_cut` | minimum two-sided prior-predictive p-value that the chosen robust MAP must reach | none (required) | Paper: 0.80 binary, 0.85 normal, 0.75 TTE; calibrate by simulating type I error / power | Always state it; never change after unblinding |
| current sample size | `n` | binary/normal: number of current control subjects; TTE: total exposure | none | data | — |
| response range | `y_range` | continuous and Poisson/TTE: range of possible current responses for the weight table | NA | wide enough to contain any plausible y | Normal: widen if observed y falls outside |
| grid size | `nbreak` | normal branch: number of grid points over `y_range` | 100 | finer grid = smaller approximation error, slower | If `wEB` returns a weight for a far grid point |
| weight grid | (hard-coded) | w = seq(0, 1, 0.01) in `R/EB_rMAP.R` | 0.01 step | not settable | — |

## Settings used in the smoke test

gMAP: `tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = 2`, 2 chains × 2000 iter (500 warmup), seed 20261019
(the same MAP fit as A5 — note the paper used HalfNormal(1)); `automixfit()` default (2 components);
`vague_prior = mixbeta(c(1, 1, 1))`; `ppp_cut = 0.80`; `n = 30`; `wEB(obj, 13)`; posterior
`postmix(robustify(map_hat, weight = w_vague, mean = 0.5, n = 1), r = 13, n = 30)`; treatment Beta(19, 13).

## Survival validation settings — 2026-11-14

Authors' 03-Sim_TTE.R: historical exposures 5/10/15/20 years; historical hazard .4; current exposure 30 years; current hazards .3/.4/.5/.6/.7; 1000 replicates each; seed=s+712. gMAP log-rate intercept N(0,10²), tau~HalfNormal(.5); vague prior centered on MAP median, rate=1. EB predictive cutoff gamma=.75; success P(hazard<.5)>.9; 20000 posterior draws per method case. Four methods: EB, MAP, rMAP50, VagueOnly. These are validation configurations, not newly selected platform defaults.

TTE vignette uses nine historical studies and current 32 events/117.6 exposure-years, vague Gamma(.38,1), and gamma .85/.90/.95; gamma .90 is used for the illustrated posterior. Details and exact frozen inputs are in code/survival_validation/ and runs/4/params.json.
