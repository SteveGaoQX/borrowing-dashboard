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

## Survival review: one discount per study or one shared discount? (working draft, 12-17--12-18)

**Model choice — [`weight_mode`](../../../engines/R/30_engine_eb_pp_survival.R#L31).**
We choose whether historical studies share a borrowing weight. For example, with
three studies, `combined` estimates three weights jointly, one per study, while
`pooled` estimates one weight and applies it to all three. In either case, the
EB model estimates the weights by maximizing the marginal likelihood of the
current control data. Each study's weight applies to its events and time at risk
in every interval. With one study, both modes give the same result.

- **(a) Maximum borrowing:** Both modes allow a weight of 1 for every study,
  so the model can use all historical events and time at risk.
  **Thus no survival EB hyperparameter sets a borrowing cap (a).**

- **(b) Response to conflict:** If one historical study disagrees with the current
  controls, `combined` can reduce that study's weight alone. With `pooled`, a
  drop in the shared weight from 1 to 0.5 halves every study's contribution,
  even if some studies agree with the current controls.
  **So `weight_mode` is a modeling choice affecting (b).** It determines
  whether borrowing backs off study by study or for all studies together.

- **(c) Numerical accuracy:** `grid_size` controls how finely the engine
  [searches for a single weight](../../../engines/R/30_engine_eb_pp_survival.R#L42)
  (one study or `pooled`). Increasing the grid from 257 to 1025 barely changed
  the maximum marginal log likelihood in the [accuracy check](../../../engines/tests/testthat/test-eb-pp-survival.R#L98).
  With multiple studies, `combined` estimates the weights without this grid.
  **So `grid_size` belongs to (c) only.** Keep it fixed at the
  [default of 257](../../../src/dynborrow/register/methods.yaml#L734).

**Authors' choices.** [Gravestock & Held (2019)](https://doi.org/10.1002/bimj.201700246)
compared Combined, Pooled and Separate for **binary** outcomes. They favored Combined;
Pooled borrowed over a narrower range of current responses. In the cure example,
Combined gave Kollef, Freire and Shorr weights (1, 0, 0); Pooled gave each 0.25
([preprint, Table 1, §§5.1 and 6](https://arxiv.org/pdf/1708.08239#page=11);
[authors' code](code/journal_supplement/Code/Examples/Section_3.R#L234)).
Separate fits each study independently and is not offered for survival.

**A3a survival check.** Both modes were applied to the same 5,000 simulated
trials per scenario in a local rerun of [run 8](runs/8/CHECK.md), scenarios 7 and 8.
One historical hazard matched the current control (0.10); the other was twice as high (0.20).

| Mode | Type I error (treatment HR 1) | Power (treatment HR 0.65) |
|---|---:|---:|
| Combined | 7.48% | 56.16% |
| Pooled | 9.62% | 52.56% |

Combined matched the [saved rejection rates](runs/8/actual.json). For Pooled,
only the [fit](run_validation.R#L86) changed to `weight_mode="pooled"`.
This one-interval comparison does not establish type I error control across drifts.

**Studio recommendation:** Consulted with codex, should probably fix `weight_mode=combined`, `engine=marginal_mle` and `grid_size=257`; tune nothing, and use `pooled` only as a sensitivity check with multiple histories.
