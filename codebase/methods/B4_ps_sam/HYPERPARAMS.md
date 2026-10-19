# B4 PS-SAM — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). Defaults read from SAMprior 3.0.0 source (`R/PS_prior.R`,
`R/SAM_weight.R`, `R/SAM_prior.R`).

## PS step (`PS_prior`)

| Hyperparameter | Meaning | Default | How to choose / when to change | Smoke test |
|---|---|---|---|---|
| `formula` | `G ~ x1 + …`, G = 1 current, 0 external; fitted on the rows passed in `data` | required | pre-specify all prognostic covariates; pass control rows only | `G ~ x1 + x2 + x3 + x4` |
| `outcome`, `study`, `treat` | column names; external controls = `study == 0 & treat == 0` | required | — | outcome, G, A |
| `ps.method` | `"Weighting"` (ATT odds weights) or `"Matching"` | Weighting | Weighting keeps more information; Matching is simpler to explain | both |
| `distance` | PS / distance model passed to MatchIt | `"glm"` (logistic) | other MatchIt distances (e.g. "gam", "randomforest", "mahalanobis") only with a reason | glm |
| `method` | MatchIt matching method (Matching) | `"nearest"` | "optimal", "full", "genetic", "cem", "exact", … per MatchIt | nearest |
| `ratio` | external controls matched per current control (Matching) | 1 | larger ratio = bigger prior, worse matches | 1 |
| caliper | maximum PS distance for a match (Matching) | 0.2, **hard-coded** (not an argument) | cannot be changed without editing the package | 0.2 |
| `trim` | keep patients with PS in [trim[1], trim[2]] (Weighting) | c(0.1, 0.9) | absolute PS bounds; with n_ext ≫ n_cur most PS are small — lower the bounds or use quantile-based bounds | c(0.1, 0.9) (140/300 trimmed) |
| weight standardisation | w_i × n*/Σw so that the weights sum to Kish's n* | fixed | — | n* = 119.1 |
| initial prior of the informative component | none: Beta(Σw*y, n* − Σw*y); normal N(ȳ*, s*²/n*) with s* the weighted SD | fixed | documented as Beta(1, 1) + data; see README | — |

## SAM step (`SAM_weight`, `SAM_prior`)

| Hyperparameter | Meaning | Default | How to choose / when to change | Smoke test |
|---|---|---|---|---|
| `delta` (δ) | clinically significant difference in the control rate (binary) or mean (continuous) | required | the smallest control-arm difference that matters clinically; package examples 0.15–0.2 (binary), 0.3–0.5 σ (continuous); calibrate by simulation | 0.2 |
| `method.w` | LRT (likelihood ratio at θ_h ± δ vs θ_h) or PPR (posterior probability ratio) | LRT | PPR when prior odds of conflict are to be stated | LRT |
| `prior.odds` | prior odds for PPR | 1 | — | — |
| `theta.h` | the external estimate the test centres on | mean of the informative prior | keep | prior mean 0.421 |
| binary clipping | θ_h ± δ clipped to [0.01, 0.99] in the LRT | fixed | matters only near 0 or 1 | — |
| `nf.prior` | vague component | Beta(1, 1) (binary) | Beta(1,1); for continuous a unit-information normal | Beta(1, 1) |
| `weight` | mixture weight passed to `SAM_prior` | from `SAM_weight` | fix it only for sensitivity analyses | 0.965 |
| decision cutoff | posterior probability threshold for "treatment better" | — | calibrate type I error under no conflict with `calibrate_cutoff_bin_2arm` / `_cont_2arm`; evaluate with `get_OC` / `eval_oc_*` | not used |

## Exact smoke-test settings

`synthetic_pscl_imbalanced_v1`, control rows; Weighting with `trim = c(0.1, 0.9)`, glm distance; Matching `nearest`,
`ratio = 1`; `SAM_weight(delta = 0.2, method.w = "LRT")` on the 50 current controls (22 responders); vague Beta(1, 1);
treatment arm Beta(1, 1); 20 000 Monte Carlo draws for P(RD > 0); seed 20261019.
