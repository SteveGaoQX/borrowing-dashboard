# B12 PIP — hyperparameters (DRAFT — not yet reviewed)

| Parameter | Meaning | WOW value | How to choose / when to change |
|---|---|---|---|
| `threshold` (alpha) | p-value the current data must reach under the prior predictive | 0.05 | the paper treats it as a tuning constant set by pre-posterior calibration; larger alpha = more robustification |
| weak component | Beta(alpha_weak, beta_weak) / N(mu_weak, tau_weak^2) | Beta(1, 1); N(0, 100^2) | the platform uses the plan's control vague prior. Its effect on the borrowing has no single direction: it enters the conflict check that picks psi, and at a given psi the posterior weights. Continuous: widening a weak component that is already wider than |ybar − its centre| gives the informative component more weight at the same psi (runs/10: weak SD 1 / 10 / 100 → 0.300 / 0.731 / 0.964), a narrower one can do the opposite (0.991 → 0.916 → 0.958); binary: the direction depends on the data; and with a weak component other than Beta(1, 1) p(psi) need not be monotone in psi (runs/10) |
| informative component | historical posterior | Beta(1 + x_h, 1 + n_h - x_h); N(mu_h, tau_h^2) | from the historical data |
| psi grid | values searched | step 0.02 (binary), 0.01 (normal) | finer grid = finer resolution of psi. The step is not a borrowing control: grids of different steps are not nested, so a coarser step does not guarantee less borrowing (24/30 against 20/80: step 0.07 → psi 0.28, step 0.08 → 0.24) |
| `S` | Monte Carlo draws for the p-value | 2000 | larger S reduces noise; better, compute the p-value exactly (binary: beta-binomial mixture; normal: mixture CDF) |

Operating characteristics with the platform defaults (runs/9, 2026-11-27, identical with register 1.1; grid_v1: p_control 0.30, 3 x 100 historical
controls, 30 or 60 current controls): with alpha 0.05 the check hardly reacts to a historical shift. The prior weight of
the informative component, 1 - psi, stays at 0.93-1.00 at shifts up to +-0.20, and with historical controls 0.10 worse
the type I error is 0.275 (n_c 30) and 0.330 (n_c 60), the highest on the grid after full pooling. When the history
agrees, PIP is almost full pooling (power 0.615 / 0.849 vs 0.627 / 0.860). So alpha 0.05 only guards against large
conflicts; choose alpha by calibrating the type I error over the drift range that matters (the platform's Track S),
not by the paper's default.

Smoke-test settings: history 20/80, current 13/30 and 24/30, alpha 0.05; normal history 0.5 ± 0.3, sigma 3, n 50, ybar 0.9 and 2.0.
