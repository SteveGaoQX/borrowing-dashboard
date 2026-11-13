# A7 BHM / EXNEX — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## Model hyperparameters (all implementations)

| hyperparameter | meaning | typical default | how to choose | when to change |
|---|---|---|---|---|
| μ prior N(m_μ, s_μ) | population mean of the EX logits | weakly informative, e.g. N(0, 2) | centre on a plausible rate; s_μ ≈ 2 on the logit scale | informative μ only with justification |
| τ prior (half-normal scale, or log-normal in OncoBayes2) | between-stratum SD of EX logits | HalfNormal(0.5) (as A5) | as A5: elicit plausible spread of rates; few strata → prior dominates | sensitivity analysis always |
| p_j | prior probability that stratum j is EX | 0.5 (2016 paper) | BHM: 1; robust MAP: 1 for historical, w for current; EXNEX: < 1 for all | Family-B scenarios (single contaminated study) |
| NEX prior N(m_j, s_j) | prior of a non-exchangeable stratum | weakly informative, ≈ unit information (logit sd ≈ 2) | centre at a neutral / historical rate; avoid very vague | if EX probabilities look forced to 1 |
| number of EX components | mixture of exchangeable populations | 1 (2016 sarcoma example: 2, second weight 0) | 1 unless subpopulations are expected | — |

## OncoBayes2 `blrm_exnex` (chosen EXNEX candidate)

| argument | meaning | smoke-test setting |
|---|---|---|
| formula | `cbind(r, n − r) ~ 1 + I(log(dose)) | 0 | group_id` (intercept + log-slope required) | dose = 1 for every stratum → slope term 0 |
| `prior_EX_mu_comp` | list of bivariate `mixmvnorm` for (intercept, log-slope) EX means | `list(mixmvnorm(c(1, 0, 0, diag(c(2^2, 1^2)))))` |
| `prior_EX_tau_comp` | list of bivariate `mixmvnorm` for the τ's | `list(mixmvnorm(c(1, 0, 0, diag(c(0.5^2, 0.25^2)))))` |
| `prior_tau_dist` | 0 fixed, 1 log-normal, 2 truncated normal | 2 (half-normal, mean 0) |
| `prior_EX_prob_comp` | matrix groups × components of prior EX probabilities, in [1e-6, 1] | (1,1,1,1), (1,1,1,0.5), (0.5,0.5,0.5,0.5) |
| `prior_NEX_mu_comp` | list of `mixmvnorm` for NEX | `list(mixmvnorm(c(1, qlogis(0.3), 0, diag(c(2^2, 1^2)))))` |
| `prior_is_EXNEX_comp` | whether NEX is allowed per component | TRUE |
| `iter`, `warmup`, `chains`, `init` | rstan sampling | 2000, 500, 2, 0.5; `set.seed(20261019)` before each call |

## bhmbasket (cross-check)

`setPriorParametersExNex(mu_mean = 0, mu_sd = 2, tau_scale = 0.5, mu_j = rep(qlogis(0.3), 4), tau_j = rep(2, 4),
w_j = 0.5)`; `performAnalyses(method_names = "exnex", n_mcmc_iterations = 4000)` after `set.seed(20261019)` (`seed`
argument deprecated). `tau_scale` is the half-normal scale (JAGS truncates τ at 0.001); `w_j` is one EX weight shared by
all strata; `tau_j` is the NEX **SD**.

## RBesT `gMAP` (plain BHM)

`tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = cbind(0, 2)`, 2 chains × 2000 iter (500 warmup),
`set.seed(20261019)`; MAC fit on all four strata, two-step fit on the three historical studies + `automixfit` +
`postmix(r = 13, n = 30)`.

## Jiayue local validation (2026-11-13; not platform defaults)

Paper priors/settings are recorded in runs/1/params.json (seed123); limits in runs/2/params.json, defect checks in runs/3/params.json, and matched continuous models in runs/4/params.json. Runs/1 uses the archived bhmbasket vignette priors. Continuous phi (variance) and sigma (SD) priors are not interchangeable. This submission does not choose new platform defaults.
