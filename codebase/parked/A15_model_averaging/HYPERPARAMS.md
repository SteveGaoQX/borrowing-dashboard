# A15 Model averaging / stacking — hyperparameters (hdbayes 0.2.0)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## `compute.ensemble.weights`

| argument | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `fit.list` | list of hdbayes fits; each must be fitted with `get.loglik = TRUE` for LOO-based weights | — | the candidate set *is* the main hyperparameter: include no-borrowing and full-pooling anchors plus the dynamic priors of interest; prespecify it | adding near-duplicate models makes stacking weights even less identified |
| `type` | "bma", "pseudobma", "pseudobma+", "stacking" | match.arg → "bma" (first listed) | stacking for prediction; pseudo-BMA+ for a stable weight summary; BMA only with carefully chosen priors | — |
| `prior.prob` | BMA prior model probabilities | uniform | prespecify | — |
| `bridge.args` | passed to `bridgesampling::bridge_sampler` (BMA) | NULL | defaults | if logml estimates are unstable |
| `loo.args` | passed to `loo::loo` | NULL (note: no `r_eff`) | pass `r_eff` if chains are autocorrelated | high Pareto k |
| `loo.wts.args` | passed to `loo::loo_model_weights` (e.g. `BB_n`, `alpha`, `optim_method`) | NULL | defaults | — |
| `iter_warmup`, `iter_sampling`, `chains`, `...` | MCMC for the normalising-constant fits (BMA only) | 1000, 1000, 4 | — | — |

## `sample.ensemble(wts, samples.mtx)`

`wts` — normalised weights; `samples.mtx` — one column of draws per model, equal lengths. Returns ensemble draws by
resampling in proportion to `wts`.

## Component-model hyperparameters

Each fit keeps its own (see A1/A2 power prior, A4 commensurate, A5/A7 BHM, A10 LEAP HYPERPARAMS.md).

## Settings used in the smoke test

Part 1 (here): Beta(1,1) no borrowing; Beta(1 + 0.5·60, 1 + 0.5·170) power prior a0 = 0.5; Beta(61, 171) pooled;
current control 13/30; 4000 Beta posterior draws per model, `set.seed(20261019)`; `loo::loo(ll)` with default
arguments; `loo::loo_model_weights(method = "stacking")` and `(method = "pseudobma", BB = FALSE)`;
`loo::stacking_weights(exact_lpd)` for the exact reference.
Part 2 (Rockfish): `y ~ treat`, binomial logit; `glm.post`; `glm.pp(a0.vals = 0.5)` and `(a0.vals = 1)` on pooled
historical; `glm.bhm` on three historical studies; `glm.commensurate` defaults (p.spike 0.1, spike N+(200, 0.1), slab
N+(0, 5)); all `get.loglik = TRUE`, 2 chains, 500 warmup, 1000 draws, seed 20261019; weights "stacking" and
"pseudobma+".
