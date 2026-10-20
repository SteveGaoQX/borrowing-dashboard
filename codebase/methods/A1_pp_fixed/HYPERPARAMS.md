# A1 — Power prior with fixed a0: hyperparameters

**DRAFT — not yet reviewed**

Chosen implementation: `engines/R/10_engine_pp_fixed.R::engine_pp_fixed_analytic` (params_schema of `PP_FIXED` in
`src/dynborrow/register/methods.yaml`), cross-checked with `BayesPPD::two.grp.fixed.a0` 1.1.3.

| Hyperparameter | Where | Meaning | Default | How to choose it | When to change it |
|---|---|---|---|---|---|
| `a0` | `params$a0` (engine); 3rd column of `historical` (BayesPPD); `d` (StudyPrior) | discount on the historical likelihood; prior ESS from history = a0·n0 | **required, no default** in the engine | Pre-specify from a design simulation: pick the largest a0 whose type I error under plausible conflict stays within the agreed bound (e.g. eq. 7 of Nikolakopoulos 2018 gives it in closed form for the normal case); or report a sensitivity grid {0, .25, .5, .75, 1} | Never after seeing the current data (that turns A1 into an unacknowledged A3-type method) |
| `a0` vector | `params$a0` of length H | one discount per historical study | common scalar | when studies differ in relevance (era, population, design) | when a study is known to be less comparable |
| `control_vague_prior` a, b | `estimand$control_vague_prior` (engine); `prior.mu.c.shape1/2` (BayesPPD) | initial Beta prior π0 on the control rate before history | Beta(1, 1) (both) | keep weakly informative; it adds a + b to the prior ESS | if the control rate is near 0 or 1, Jeffreys Beta(0.5, 0.5) is an alternative — report it |
| `treatment_prior` a, b | `estimand$treatment_prior` | prior on the treatment rate (no borrowing) | Beta(1, 1) | as for the control initial prior | — |
| `engine` | `params$engine` | `analytic` (reference) or `BayesPPD` (cross-check) | `analytic` | keep `analytic` | use `BayesPPD` only to reproduce a cross-check |
| `n_draws`, `seed`, `credible_level` | `execution` | Monte Carlo draws for the risk difference only (control and treatment summaries are exact) | set by the caller; tests use 20000, seed 1, 0.95 | 20000 gives MC error ≈ 0.001 on the risk-difference mean | raise for tail probabilities near decision thresholds |

Package-specific settings that matter when cross-checking (not used by the engine): BayesPPD `two.grp.fixed.a0` has
`nMC = 10000`, `nBI = 250` (used only for the Normal type); hdbayes `glm.pp` puts N(0, 10²) on regression coefficients
(`beta.sd`), so its "no-borrowing" prior is not Beta(1, 1); psborrow2 accepts one scalar a0 (`power_par`).

## Settings used in the smoke test (2026-10-19)

Historical control 20/80, current control 13/30, treatment 18/30; `a0 = 0.5`; Beta(1, 1) control initial prior and
treatment prior; `execution = list(seed = 20261019, n_draws = 20000, credible_level = 0.95)`; StudyPrior
`binom.PP.FIX(x = 20, n = 80, d = 0.5)`; hdbayes block (needs CmdStan; not run on this Mac): `glm.pp(y ~ 1, binomial("logit"),
a0.vals = 0.5, iter_warmup = 500, iter_sampling = 500, chains = 1, seed = 20261019)`.
