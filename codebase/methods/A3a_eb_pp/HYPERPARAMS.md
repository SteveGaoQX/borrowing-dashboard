# A3a — Empirical-Bayes power prior: hyperparameters

**DRAFT — not yet reviewed**

Chosen implementation: `StudyPrior::binom.PP.EB` 0.0.16 (`R/binom.PP.EB.R`).

| Hyperparameter | Argument | Meaning | Default | How to choose it | When to change it |
|---|---|---|---|---|---|
| initial prior a, b | `p.prior.a`, `p.prior.b` | Beta initial prior π0 on the control rate | 1, 1 | weakly informative; enters the marginal and the posterior | rates near 0/1. Note `binom.PP.EB.Sep` ignores these and always uses Beta(1, 1) |
| current data | `X`, `N` | current control successes and size; δ̂ depends on them | `X` missing → computed for every X in 0:N | give the observed X with `mix = TRUE` | — (with `mix = FALSE` and a single `X` the returned function errors; see README) |
| `max.dn` | `max.dn` | cap on the borrowed sample size Σ δ_h n_h (δ rescaled if exceeded) | `FALSE` (no cap) | set to a prespecified maximum prior ESS (e.g. half the current control size) if regulators require a cap | when Combined gives full weight to a large study |
| multi-study rule | function choice | Combined (`binom.PP.EB`), Separate (`binom.PP.EB.Sep`), Pooled (no function; one common δ) | Combined | Combined is the paper's recommended EB variant | Pooled when studies are judged exchangeable a priori |
| optimizer | inside `binom.PP.EB` | `BB::spg`, start 0.005 per study, box [0, 1], default tolerances | fixed in code | — | for H > 1 re-check with a multistart optimizer (smoke test does this) |
| `mix` | `mix` | return a `mixture.prior` object (with attribute `powers` = δ̂) or a density function | `FALSE` | use `TRUE` | — |
| `mc.cores` | `mc.cores` | parallel over X values (`parallel::mclapply`) | 1 | 1 for a single X | when computing δ̂ for all X in 0:N (design / OC work) |
| `normal.PP.EB` inputs | `x`, `sd`, `X`, `SD` | historical means and their standard errors, current mean and SE (not patient-level SDs) | — | pass standard errors σ/√n | — |

There is no type I error calibration parameter: EB has none (that is the difference from A3b).

## Settings used in the smoke test (2026-10-19)

`binom.PP.EB(x = 20, n = 80, X = 13, N = 30, mix = TRUE)` with defaults (Beta(1, 1), no cap); treatment Beta(1, 1).
Paper checks: `binom.PP.EB(49, 193, X = 61, N = 302)`, `binom.PP.EB(62, 91, X = 111, N = 171)`; 2019 Table 1:
`binom.PP.EB` / `binom.PP.EB.Sep` with x = (50, 47, 70), n = (88, 67, 111), X = 18, N = 34 and x = (13, 15),
n = (88, 122), X = 7, N = 34. Reference optimizers: `optimize(tol = 1e-10)`; multistart `optim(L-BFGS-B)` from the
3^H grid {0.05, 0.5, 0.95}^H. Seed 20261019 (nothing in the test is random).

## Survival extension

`engine = marginal_mle`; `weight_mode = combined` (default, study-specific discounts) or `pooled` (one common discount); `grid_size = 257` (65?4097). The estimand supplies proper positive Gamma shape and rate. Discounts are fitted using current control data only.
