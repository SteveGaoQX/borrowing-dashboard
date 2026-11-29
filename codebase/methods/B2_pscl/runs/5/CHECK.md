# B2 runs/5: PSCL adapter against an independent implementation (continuous)

Status (2026-11-26, Sijia): **passed.** 6 configurations plus the A = 0 hand computation, every number within 1e-12.

## What is checked

Dataset `synthetic_pscl_continuous_imbalanced_v1` (identity-link outcome, residual SD 6, external covariates shifted
0.5 SD), 5 strata, allocation `distance` / `inverse_distance`, A ∈ {0, 40, 150}, jackknife SE, Wald 95 %: the engine
against `pscl_reference(outcome_type = "continuous")` with psrwe's overlaps, for mean_control, mean_treatment and
mean_difference (estimate, SE, both limits) and A_s, λ_s. Plus A = 0 by hand from psrwe's strata: post-stratified
current-only means with sample-SD / √n SEs.

## Result (actual.json)

| quantity | max difference | tolerance |
|---|---|---|
| adapter vs reference, 6 configurations | 7.1e-15 | 1e-12 |
| A = 0 vs by hand | 1.1e-16 | 1e-12 |
| adapter vs the frozen values in expected.json | 4.6e-14 | 1e-12 |

The same comparison runs in `engines/tests/testthat/test-continuous.R` ("continuous PSCL equals the independent
reference").

## Rerun

```
cd codebase/methods/B2_pscl/runs/5 && Rscript run.R
```

Expected values are frozen with R 4.5.1 (the version in engines/renv.lock) and psrwe 3.2.2. psrwe computes the
overlap with `density()`, whose grid changed in R 4.4: values frozen on R 4.3.3 differ by up to 0.10 in the
inverse_distance borrowed amounts at A = 150, so compare on R 4.4 or later.
