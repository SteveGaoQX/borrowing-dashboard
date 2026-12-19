# A5 MAP / robust MAP — hyperparameters (RBesT)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | RBesT argument | meaning | default (RBesT / platform register) | how to choose | when to change |
|---|---|---|---|---|---|
| between-study SD prior | `gMAP(tau.dist, tau.prior)` | prior on τ (logit scale for binary) | RBesT requires it; platform default HalfNormal(1) since register RMAP 1.3 (HalfNormal(0.5) before) | Elicit from the plausible spread of control rates: a new study's logit rate lies within μ ± 1.96 τ, so τ = 0.5 allows roughly a 2.7-fold odds range either side of the mean. Neuenschwander et al. 2010 tabulate reference τ categories on the logit scale (check the paper before quoting them) | Few studies (τ prior dominates); sensitivity analysis always |
| intercept prior | `gMAP(beta.prior)` | prior on μ (population mean, logit) | RBesT: N(0, sd); location defaults to 0 (prints "Assuming default prior location for beta: 0") and, for a binary endpoint, sd defaults to 2 when not given; platform `beta_prior_sd` 2, settable in the register since 2026-10-25 (engine-only before) | Weakly informative; sd 2 on the logit scale covers ~0.02–0.98 | Rarely |
| MCMC | `gMAP(chains, iter, warmup, thin)` | sampler for the meta-analysis | RBesT options (`RBesT.MC.*`); platform 4 / 6000 / 2000 | Increase if RBesT warns "less than 1000 independent draws" | Always check `map$Rhat.max` |
| number of mixture components | `automixfit(Nc = ...)` | Beta components approximating the MAP prior | AIC over Nc = 1:4; platform `n_components` 3 = upper bound: automixfit tries 1..3 components and keeps the lowest AIC (k = 6) | Check `plot(map_hat)$mix`; for reproducibility pin the mixture (MDS-1 ships it) | When the MAP is multimodal or heavy-tailed |
| robust weight w | `robustify(weight = w)` | prior weight of the **vague** component | platform 0.2; Mix50 = 0.5 | Prespecify; 0.1–0.5 is common; trade-off between ESS and protection under conflict, checked by OCs | Use tipmap to report the tipping-point w |
| vague component | `robustify(mean, n)` | location and size of the vague component | mean must be given (binary: platform `robust_mean`, default 0.5, passed to `robustify(mean)` since 2026-10-25; before, the platform ignored it and copied `estimand.control_vague_prior`); n = 1 → Beta(1,1) for binary (RBesT builds `mixbeta(c(1, mean, n + 1), param = "mn")`, i.e. Beta(2m, 2(1−m))); any mean other than 0.5 gives a Beta parameter below 1, where the ELIR ESS is undefined, so the platform fixes it at 0.5 for binary (Steve, 2026-10-25; reopen with a continuous endpoint) | Unit-information prior centred at the null / a neutral value | Normal / Poisson endpoints: set `mean` and `sigma` explicitly |
| ESS method | `ess(mix, method)` | prior effective sample size | elir (platform default), moment, morita all reported | Report all three; compare like with like | — |

## Settings used in the smoke test

`gMAP(cbind(r, n - r) ~ 1 | study, family = binomial, tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = 2,
chains = 2, iter = 2000, warmup = 500)` after `set.seed(20261019)`; `automixfit()` default (chose 2 components);
`robustify(weight = 0.2, mean = 0.5)` (Beta(1,1)); `postmix(r = 13, n = 30)`; treatment Beta(1 + 18, 1 + 12);
`pmixdiff(post_t, post_c, 0, lower.tail = FALSE)`.
