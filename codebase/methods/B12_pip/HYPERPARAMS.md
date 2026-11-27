# B12 PIP — hyperparameters (DRAFT — not yet reviewed)

| Parameter | Meaning | WOW value | How to choose / when to change |
|---|---|---|---|
| `threshold` (alpha) | p-value the current data must reach under the prior predictive | 0.05 | the paper treats it as a tuning constant set by pre-posterior calibration; larger alpha = more robustification |
| weak component | Beta(alpha_weak, beta_weak) / N(mu_weak, tau_weak^2) | Beta(1, 1); N(0, 100^2) | as vague as the parameter scale allows |
| informative component | historical posterior | Beta(1 + x_h, 1 + n_h - x_h); N(mu_h, tau_h^2) | from the historical data |
| psi grid | values searched | step 0.02 (binary), 0.01 (normal) | finer grid = finer adaptation |
| `S` | Monte Carlo draws for the p-value | 2000 | larger S reduces noise; better, compute the p-value exactly (binary: beta-binomial mixture; normal: mixture CDF) |

Operating characteristics with the platform defaults (runs/9, 2026-11-27; grid_v1: p_control 0.30, 3 x 100 historical
controls, 30 or 60 current controls): with alpha 0.05 the check hardly reacts to a historical shift. The prior weight of
the informative component, 1 - psi, stays at 0.93-1.00 at shifts up to +-0.20, and with historical controls 0.10 worse
the type I error is 0.275 (n_c 30) and 0.330 (n_c 60), the highest on the grid after full pooling. When the history
agrees, PIP is almost full pooling (power 0.615 / 0.849 vs 0.627 / 0.860). So alpha 0.05 only guards against large
conflicts; choose alpha by calibrating the type I error over the drift range that matters (the platform's Track S),
not by the paper's default.

Smoke-test settings: history 20/80, current 13/30 and 24/30, alpha 0.05; normal history 0.5 ± 0.3, sigma 3, n 50, ybar 0.9 and 2.0.
