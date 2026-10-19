# A3b — PDCCPP: hyperparameters

**DRAFT — not yet reviewed**

Chosen implementation: in-house `reference_impl.R` (functions `pdccpp_gamma`, `pdccpp_gamma_numeric`,
`pdccpp_posterior`, `pttp_gamma`, `typeI_fixed_gamma`, `typeI_rule`). Not the authors' code.

| Hyperparameter | Argument | Meaning | Default | How to choose it | When to change it |
|---|---|---|---|---|---|
| z_{1−c/2} (equivalently c = 2(1 − Φ(z))) | `z` | half-width, in predictive SDs, of the interval inside which the current mean must lie; larger z → more borrowing | none (design parameter) | calibrate: find z such that `typeI_rule(pdccpp_gamma, …)` equals the target α_d for the planned n0, n1, μ0, σ², η; search on (0, z^m), z^m = (μ0 − CV_B)/σ_pr (paper §3.3). z = 1 reproduces EB (A3a) | whenever n1, η or the historical summary changes |
| η | `eta` | posterior-probability threshold of the decision rule P(μ > 0 \| D) > η | none | from the trial's decision rule (paper: 0.95 one-sample, 0.975 two-group) | — |
| σ² | `s2` | known outcome variance (one-sample); 2 for the two-group standardized difference with σ = 1 per arm | none | from the design; the method assumes it known | if σ² is estimated, the rule is not covered by the paper |
| μ0, n0 | `mu0`, `n0` | historical mean (or effect δ0) and size (per group in the two-group case) | — | data | — |
| n1 | `n1` | current sample size (per group in the two-group case) | — | design | — |
| initial prior | (fixed) | flat initial prior π0 | flat | fixed by the paper | — |
| integration grid | `n_grid`, `width_sd` in `typeI_rule` | numerical integration of the rejection indicator over x̄ ~ N(0, σ²/n1) | 400001 points over ±10 SD | 200001 already reproduces the paper's α to 4 decimals | increase near a calibration target |

## Settings used in the smoke test (2026-10-19)

1. Closed form vs eq. (4) root: μ0 = 0.4, σ² = 1, n0 = 10, n1 = 50, z = 0.5, x̄ ∈ {−0.6, −0.59, …, 1.4}.
2. z = 1 vs `StudyPrior::normal.PP.EB(x = 0.4, sd = sqrt(1/10), X = 0, SD = sqrt(1/50))`.
3. Table 1: s2 = 2, n0 = 21, n1 = 42 (and 41 for comparison), μ0 = δ0 = 0.76, x̄ = δ̂ = 0.58, η = 0.975, z ∈ {0.385, 0.475};
   α_d with `n_grid = 200001`.
4. §6: s2 = 1, n0 = 5, n1 = 50, μ0 = 0.4, η = 0.95; PDCCPP z = 0.326, PTtP z* = 0.397, fixed γ = 0.647; `n_grid = 400001`.
Nothing random (seed 20261019 set for form only).

Note: check 2 needs StudyPrior (installed in `codebase/.library` on this Mac from the CRAN-archive optimr route, see
`../A3a_eb_pp/README.md`); where StudyPrior is absent (e.g. Rockfish before it is installed there) check 2 is recorded
as NA and skipped, the other checks still gate the status.
