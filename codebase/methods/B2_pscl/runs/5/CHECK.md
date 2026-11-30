# B2 runs/5: PSCL adapter against an independent implementation (continuous)

Result: passed. 6 configurations and the A = 0 hand computation, every number within 1e-12.

Dataset `synthetic_pscl_continuous_imbalanced_v1` (identity link, residual SD 6, external covariates shifted 0.5 SD),
5 strata, `distance` / `inverse_distance`, A ∈ {0, 40, 150}: the engine against `pscl_reference(outcome_type =
"continuous")` for the two means and their difference (estimate, SE, limits), A_s and λ_s. A = 0 is also done by hand
(post-stratified means, SD / √n).

| quantity | max difference | tolerance |
|---|---|---|
| adapter vs reference | 7.1e-15 | 1e-12 |
| A = 0 vs by hand | 1.1e-16 | 1e-12 |
| adapter vs the frozen values in expected.json | 4.6e-14 | 1e-12 |

The same comparison is in `engines/tests/testthat/test-continuous.R`.

Rerun: `cd codebase/methods/B2_pscl/runs/5 && Rscript run.R`
