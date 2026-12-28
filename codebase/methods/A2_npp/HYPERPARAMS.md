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

## Survival: which settings should Studio tune?(Working draft 12-13--12-15, 12-17)
The roles of these hyper params are one of these:  (a) it controls maximum available borrowing, (b) it controls withdrawal of borrowing under conflict.

The [survival engine](../../../engines/R/28_engine_npp_survival.R#L12) uses one
random discount `a0` for all historical controls and time intervals. It multiplies
both historical events and time at risk by `a0`. Current control data update that
weight; Studio chooses its **prior**, `a0_prior = Beta(a,b)`.

- **Mean, m = a/(a+b):** sets the expected historical fraction before seeing the
  current controls. A higher m favors more borrowing at the same concentration.
  This is closest to role (a), but neither shape sets a hard cap below 1.
- **Concentration, k = a+b:** it mainly controls how readily borrowing backs off
  under conflict (b). At fixed m, the prior variance is `m(1-m)/(k+1)`. A large
  k keeps the weight near m even under conflict; it also limits upward movement
  under agreement. To vary these separately, set `a=m*k` and `b=(1-m)*k`.

**Authors' choices.** [Neuenschwander et al. (2009), Table I, p. 3564](https://doi.org/10.1002/sim.3722)
kept Beta(1,1) across four binary scenarios. It is also the
[platform default](../../../src/dynborrow/register/methods.yaml#L215) for binary,
continuous and survival, and the [hdbayes survival default](../../packages/hdbayes/R/pwe_npp.R#L147).
The interpretation of m and k is the same across endpoints; no single pair is optimal for every design.

- [Ibrahim et al. (2015), §8, Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4626399/)
  varied b over 1, 5 and 10 with a=1. At γ=0.95 and a control rate of 8%, power
  fell from 94.5% to 91.6% to 86.8%, and type I error from 7.0% to 6.1% to 5.3%.
  This was a binary design with study-specific weights. Both m and k changed.
- [Shen et al. (2026), pp. 123–125, Table 5](https://journal.r-project.org/articles/RJ-2026-009/RJ-2026-009.pdf#page=13)
  used Beta(1,1) in a survival example and Beta(1000,1000) as a check against
  fixed `a0=0.5`. Power was 76.8% vs 77.0%; type I error was 2.8% vs 2.9%.
  This illustrates how high concentration can mimic a fixed weight. Their
  proportional hazards model differs from A2, so these are not A2 performance estimates.

**A2 survival example.** One interval, Gamma(shape=1, rate=10) initial hazard
prior and 40 historical events in 400 person-months. The last two columns show
posterior mean `a0` for 10 or 30 current control events in 100 person-months.

| Prior | Mean m | Concentration k | Agreement (10) | Conflict (30) |
|---|---:|---:|---:|---:|
| Beta(1,1) | 0.500 | 2 | 0.544 | 0.080 |
| Beta(1,5) | 0.167 | 6 | 0.198 | 0.051 |
| Beta(1,10) | 0.091 | 11 | 0.110 | 0.039 |
| Beta(5,5) | 0.500 | 10 | 0.508 | 0.340 |

Beta(1,1) and Beta(5,5) have the same mean. Under conflict the more concentrated
prior retained about four times as much weight. This checks borrowing, not power or type I error.

**Numerical settings (c):** keep quadrature and `grid_size=2001` fixed;
the [survival checks](../../../engines/tests/testthat/test-survival-npp.R#L28)
compare against adaptive integration and a finer grid.

**Studio recommendation:** fix `a=1` and try [`b ∈ {1,5,10}`](../../../benchmark/param_sensitivity/realistic_ranges.yaml#L31) first (higher b lowers m and raises k); keep one shared discount and quadrature at 2001 nodes per pass, choosing the highest zero-drift power within the error budget.
