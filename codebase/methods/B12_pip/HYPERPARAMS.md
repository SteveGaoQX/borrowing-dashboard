# B12 PIP — hyperparameters (DRAFT — not yet reviewed)

| Parameter | Meaning | WOW value | How to choose / when to change |
|---|---|---|---|
| `threshold` (alpha) | p-value the current data must reach under the prior predictive | 0.05 | the paper treats it as a tuning constant set by pre-posterior calibration; larger alpha = more robustification |
| weak component | Beta(alpha_weak, beta_weak) / N(mu_weak, tau_weak^2) | Beta(1, 1); N(0, 100^2) | as vague as the parameter scale allows |
| informative component | historical posterior | Beta(1 + x_h, 1 + n_h - x_h); N(mu_h, tau_h^2) | from the historical data |
| psi grid | values searched | step 0.02 (binary), 0.01 (normal) | finer grid = finer adaptation |
| `S` | Monte Carlo draws for the p-value | 2000 | larger S reduces noise; better, compute the p-value exactly (binary: beta-binomial mixture; normal: mixture CDF) |

Smoke-test settings: history 20/80, current 13/30 and 24/30, alpha 0.05; normal history 0.5 ± 0.3, sigma 3, n 50, ybar 0.9 and 2.0.
