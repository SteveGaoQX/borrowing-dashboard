# A2 — Normalized power prior: hyperparameters

**DRAFT — not yet reviewed**

Chosen implementation (NPP 2.0): binary `engines/R/11_engine_npp.R::engine_npp_quadrature` (common a0); survival
`engines/R/35_engine_power_prior_survival.R` (hdbayes `pwe.npp`, docs/design/SURVIVAL_ENDPOINT.md; quadrature as reference);
continuous `engines/R/35_engine_power_prior_hdbayes.R::engine_npp_hdbayes` (hdbayes 0.2.0 `lm.npp`, one a0 per historical
study, the variance estimated; docs/design/POWER_PRIOR_HDBAYES.md), with the quadrature engine as the continuous reference
(params_schema of `NPP` in `src/dynborrow/register/methods.yaml`); binary cross-checks NPP 0.7.0 `BerNPP_MCMC`, BayesPPD
1.1.3 `two.grp.random.a0`.

| Hyperparameter | Where | Meaning | Default | How to choose it | When to change it |
|---|---|---|---|---|---|
| `a0_prior` = Beta(c, d) | `params$a0_prior` (engine); `prior$delta.alpha/beta` (NPP); `prior.a0.shape1/2` (BayesPPD, one per study) | prior on the discount | Beta(1, 1) everywhere | choose by simulated operating characteristics (type I error under the largest plausible conflict, power under agreement); Beta(1,1) has prior mean ESS n0/2 | lower the mean (e.g. Beta(1, 3)) when the history is less trusted; Beta(0.5, 0.5) as a sensitivity check |
| `control_vague_prior` a, b | `estimand$control_vague_prior`; `prior$p.alpha/p.beta` (NPP); `prior.mu.c.shape1/2` (BayesPPD) | initial Beta prior π0 on the control rate | Beta(1, 1) | weakly informative; enters C(a0) | rates near 0/1 |
| `grid_size` | `params$grid_size` | a0 nodes per pass of the two-pass logit-scale quadrature (since 2026-10-27; a midpoint grid in a0 before) | 2001 (schema minimum 201) | 2001 equals adaptive integration to 1e-6, including very large conflicting histories (test-npp-quadrature.R) | rarely; 501 vs 4001 differ by < 1e-4 on p_c |
| `engine` | `params$engine` | binary: `quadrature`, `NPP`, `BayesPPD`; continuous and survival: `hdbayes`, `quadrature` (reference) | binary `quadrature`; continuous and survival `hdbayes` | keep the default | the others to reproduce a cross-check or a benchmark |
| `adjust`, `mcmc` | `params` (continuous engine hdbayes) | fit the participant-level covariates; chains, iter, warmup, adapt_delta, max_treedepth | `true`; 4, 3000, 1000, 0.95, 10 | defaults | `adjust = false` for the unadjusted analysis |
| `mcmc$n_iter`, `mcmc$burnin` | `params$mcmc` (package engines only) | MCMC length | n_iter = `execution$n_draws`, burnin 2000 | ≥ 40000 draws for 0.01 accuracy on p_c (test-package-engines.R) | — |
| `MCMCmethod`, `rw.logit.delta`, `ind.delta.alpha/beta` | NPP `BerNPP_MCMC` | δ (= a0) proposal: independence ('IND', Beta(1,1) proposal) or random walk on logit δ (variance (NPP man page: variance of the random-walk proposal on logit(delta)) 0.1) | 'IND', 0.1, 1, 1 | IND is fine for one parameter | RW if acceptance is low |
| `lower.limits`, `upper.limits`, `slice.widths` | BayesPPD | bounds and slice width per a0 | 0, 1, 0.1 | defaults | restrict lower bound for improper-prior normal models |
| `n_draws`, `seed`, `credible_level` | `execution` | MC draws for the risk difference and the package samplers | caller | 20000 | — |

hdbayes (Rockfish): `glm.npp(..., a0.lognc, lognc, a0.shape1 = 1, a0.shape2 = 1, beta.sd = 10 by default)` requires a
grid of log C(a0) from `glm.npp.lognc` (bridge sampling) — its grid density is a hyperparameter of accuracy.

## Settings used in the smoke test (2026-10-19)

Historical 20/80, current control 13/30, treatment 18/30; `a0_prior = Beta(1, 1)`, control and treatment initial priors
Beta(1, 1); `grid_size = 2001`; package engines `mcmc = list(n_iter = 2000, burnin = 500)`;
`execution = list(seed = 20261019, n_draws = 2000, credible_level = 0.95)`; NPP `MCMCmethod = "IND"`; BayesPPD slice
width 0.1. hdbayes block (needs CmdStan; not run on this Mac): 21-point a0 grid, `glm.npp.lognc` 500 + 500 iterations, `glm.npp` 500 + 1000, one chain.
