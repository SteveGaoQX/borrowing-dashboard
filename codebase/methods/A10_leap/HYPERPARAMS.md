# A10 LEAP — hyperparameters (hdbayes `glm.leap`, 0.2.0)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| argument | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `formula`, `family` | GLM for current and historical data | — | must include informative covariates for binary outcomes (identifiability) | — |
| `data.list` | list(current, historical₁, …); historical sets are stacked into one | — | — | — |
| `K` | number of latent classes | 2 | 2 unless several distinct non-exchangeable subpopulations are expected | sensitivity: K = 3 |
| `prob.conc` | Dirichlet concentration for class probabilities (Beta for K = 2) | vector of 1s (uniform) | uniform unless prior information on the exchangeable fraction exists | if γ is weakly identified, the result is prior-sensitive — report it |
| `gamma.lower`, `gamma.upper` | bounds on γ = P(exchangeable) | 0, 1 | restrict (e.g. ≥ 0.1) only with a design reason | degenerate checks (γ fixed at 1 → pooling) |
| `beta.mean`, `beta.sd` | normal prior on coefficients (p × K) | 0, 10 | weakly informative; sd 10 on the logit scale is very flat | separation / sparse cells |
| `disp.mean`, `disp.sd` | half-normal priors on dispersions (non-binomial/Poisson families) | 0, 10 | weakly informative | — |
| `offset.list` | offsets (matrix per data set, columns = classes) | 0 | exposure for Poisson | count endpoints |
| `get.loglik` | return pointwise log-likelihood (needed for A15 stacking) | FALSE | TRUE when the fit enters an ensemble | — |
| `iter_warmup`, `iter_sampling`, `chains`, `...` | CmdStan sampling (seed via `seed =`) | 1000, 1000, 4 | increase if R-hat > 1.01 | — |

## Settings used in the smoke test (needs CmdStan; not run on this Mac)

Simulated data with `set.seed(20261019)`: current 60 subjects (30/30), historical 230 controls, x ~ N(0,1),
logit p = −1 + 0.8 x + 0.5 treat, 30% of historical subjects with intercept shift +1.5.
`glm.leap(y ~ treat + x, binomial("logit"), list(curr, hist), K = 2, prob.conc = c(1, 1), beta.mean = 0,
beta.sd = 10, gamma.lower = 0, gamma.upper = 1, chains = 2, iter_warmup = 500, iter_sampling = 500,
seed = 20261019, refresh = 0)`.
