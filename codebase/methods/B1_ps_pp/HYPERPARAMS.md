# B1 PS-integrated power prior — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). Defaults read from the loaded code (psrwe 3.2-2, beastt 0.0.3).

## psrwe route (`psrwe_est` → `psrwe_borrow` → `psrwe_powerp`)

| Hyperparameter | Meaning | Default | How to choose / when to change | Smoke test |
|---|---|---|---|---|
| `v_covs`, `ps_fml` | covariates of the PS model; `ps_fml = NULL` builds main-effects logistic | NULL (all `v_covs`, linear) | pre-specify; include every prognostic covariate that differs between sources; add interactions only with a reason | x1–x4, linear |
| `ps_method` | PS model | `"logistic"` (alt. `"randomforest"`) | logistic unless the balance diagnostics fail | logistic |
| `nstrata` | number of PS strata S | 5 | 5 is the papers' choice; fewer with small current arms (aim ≥ ~10 current controls and ≥ 10 external per stratum) | 5 |
| `stra_ctl_only` | RCT: cut strata on current controls only (TRUE) or on the whole current trial (FALSE) | TRUE | Chen et al. 2024 (B3) cut on the whole trial (MDS-1 adapter M7, from the paper's Table 8); the B2 platform engine uses TRUE; not checked for Lu 2022; state which | TRUE |
| `trim_ab` | trim external patients with PS outside the current range | `"both"` | keep `"both"`; `"none"` only for a sensitivity analysis | both |
| `total_borrow` (A) | total external patients' worth of information to borrow | required | pre-specify, e.g. a fraction of the current control size (A ≤ n_c is common); report realised vs requested; run a grid | 40 |
| `method` (allocation of A) | split by overlap `"distance"`, `"inverse_distance"`, `"n_current"`, `"n_external"` | `"distance"` | distance gives more to strata where the populations overlap more | distance |
| `metric` (in `psrwe_borrow(...)` → `summary`) | similarity measure per stratum | `"ovl"` overlap coefficient (also ksd, astd, std, abd, ley, mhb, omkss) | keep ovl | ovl |
| `min_n0` | strata with fewer external patients get overlap 0 (no borrowing) | 10 | raise if strata are noisy; for continuous outcomes a stratum with overlap 0 while A > 0 makes psrwe_powerp fail (runs/1) | 10 |
| `outcome_type` | `"binary"` or `"continuous"` | continuous | match the endpoint | binary |
| `prior_type` | a_s fixed at A·r_s/n_ext,s (`"fixed"`) or a Dirichlet(r) prior on the split (`"random"`) | fixed | fixed is the published primary; random is exploratory | fixed |
| initial prior | binary: Beta(1, 1) per stratum; continuous: N(0, 1000) when A = 0, Cauchy(0, 2.5) on the SD | hard-coded in Stan | not exposed | — |
| `chains`, `iter`, `warmup`, `control` (→ `rwe_stan`) | rstan settings | 4, 2000, 1000, adapt_delta 0.95 | defaults for reporting; fewer for tests | 2, 1000, 500 |
| `seed` | sets the global RNG (3.2-2 does not restore it) | NULL | always set | 11 |

`psrwe_powerp_watt` adds `mcmc_method` ("rstan", "analytic", "wattcon"), `tau0_method` ("Wang2019", "weighted") and
`ipw_method` ("Heng.Li", "Xi.Ada.Wang") — the IPW/ATT variants of [66]; not used here.

## beastt route

| Hyperparameter | Meaning | Default | How to choose / when to change | Smoke test |
|---|---|---|---|---|
| `model` (calc_prop_scr) | one-sided PS formula `~ x1 + …`; fitted by `glm(binomial)` on current controls + external | required | pass only the arms to be balanced (current controls and external controls) | `~ x1+x2+x3+x4` (binary), `~ x1+x2+x3` (TTE) |
| IPW | ATT odds weight e/(1 − e) for external, 1 for internal | fixed formula | — | — |
| `trim_ps(low, high, quantile)` | drop external patients with extreme PS (absolute or quantile) | no trimming | trim if `prop_scr_hist` shows external PS near 0/1 | not used |
| `rescale_ps(n or scale_factor)` | rescale external weights so they sum to n | not rescaled (sum of raw weights) | set n to cap the prior's size (e.g. ≤ n current controls) | not used (sum 48.9 binary, 75.2 TTE) |
| initial prior (power prior) | binary: Beta(a, b); normal: normal (+ `external_sd`); Weibull: N(μ, σ) on intercept β0 and half-normal(`shape`) on the shape α | required | vague: Beta(0.5, 0.5); N(0, 10); shape scale 50 (vignettes) | Beta(0.5,0.5); N(0,10), 50 |
| `approximation` (Weibull) | Laplace (mode + inverse Hessian) or MCMC moments of the power prior | Laplace | MCMC (35 000 iterations by default) to check the Laplace normal approximation | Laplace |
| robust mixture weights | prior weight on informative vs vague component | 0.5 / 0.5 (vignettes) | the prior probability that the external data are relevant; lower = more cautious | 0.5/0.5 |
| vague component | binary: user Beta (vignette Beta(0.5, 0.5)); MVN: same mean, covariance × n (`robustify_mvnorm(prior, n)`; vignette n = number of external events) | — | n = number of external events gives "one event's worth" | Beta(0.5,0.5); n = 163 events |
| `analysis_time` | time(s) t for S(t) | required | the landmark of the estimand | 12 |
| `calc_post_weibull` sampler (`...` → rstan) | warmup / iter / chains | 15 000 / 45 000 / 1 | defaults for reporting; fewer for tests | 1000 / 2000 / 1, seed 7 and 8 |

## Exact smoke-test settings

`smoke_test.R`, seed 20261019; psrwe part on `synthetic_pscl_imbalanced_v1`: logistic PS on x1–x4, 5 strata,
stra_ctl_only TRUE, trim both, A = 40 by distance, binary, fixed, 2 chains × 1000 (warm-up 500), seed 11. beastt binary:
same data, Beta(0.5, 0.5) initial and vague, 0.5/0.5 mixture. beastt Weibull: simulated as in the script header,
N(0, 10) intercept prior, half-normal scale 50, Laplace, `robustify_mvnorm(n = external events)`, 0.5/0.5, t = 12.
