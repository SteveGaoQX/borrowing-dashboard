# A11 Bayesian discount prior — hyperparameter guide (bayesDP 1.3.8, `bdpbinomial`)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | meaning | bayesDP default | platform default | how to choose | when to change |
|---|---|---|---|---|---|
| `discount_function` | map from p̂ to α: `"weibull"`, `"scaledweibull"`, `"identity"` | `"identity"` | `"weibull"` | Weibull for a sharp, prespecified switch-off; identity for proportional discounting | sensitivity analysis; identity when a smooth discount is preferred |
| `weibull_shape` (k) | steepness of the Weibull discount | 3 | 3 | keep 3 unless operating characteristics demand otherwise | larger k → more step-like |
| `weibull_scale` (λ) | location of the switch: α ≈ 0.63·α_max at p̂ = λ | 0.135 | 0.135 | simulate type I / power over the plausible range of true control rates and pick λ | the most influential knob; report a grid |
| `alpha_max` | upper bound on α | 1 | 1 | 1 for full borrowing when compatible | < 1 to cap borrowing (does not change p̂) |
| `fix_alpha` | hold α at α_max (a fixed power prior) | FALSE | FALSE | FALSE in analysis | TRUE only for degenerate checks |
| `a0`, `b0` | initial Beta prior for every arm and for the historical data | 1, 1 | 1, 1 (from the estimand's vague prior) | Beta(1,1) | Jeffreys Beta(0.5, 0.5) as sensitivity |
| `method` | `"fixed"` (one α) or `"mc"` (α per draw) | `"mc"` | `"fixed"` | `"fixed"` (what the platform validates) | `"mc"` only to reproduce bayesDP examples |
| `number_mcmc` | number of Monte Carlo draws for p̂ and posteriors | 10000 | 10000 | ≥ 20000 when p̂ is near the steep part of the discount function | increase until α is stable to 0.01 |
| `compare` | return treatment − control draws in `$final` | TRUE | — | TRUE | — |
| historical treatment (`y0_t`, `N0_t`) | discount on the treatment arm too | NULL | not used (no treatment borrowing) | leave NULL for historical-control borrowing | single-arm device trials |

## Settings used in the smoke test

`y_t = 18, N_t = 30, y_c = 13, N_c = 30, y0_c = 20, N0_c = 80`; `discount_function = "weibull"`, `weibull_shape = 3`,
`weibull_scale = 0.135`, `alpha_max = 1`, `fix_alpha = FALSE`, `a0 = b0 = 1`, `method = "fixed"`, `number_mcmc = 20000`,
`set.seed(20261019)`. Closed-form reference computed in the script with `integrate()` (rel.tol 1e-10).
