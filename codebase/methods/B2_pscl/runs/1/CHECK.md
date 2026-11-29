# B2 runs/1: PSCL adapter against an independent implementation (binary)

Status (2026-11-26, Sijia): **passed.** 18 configurations, every compared number within 1e-12.

## What is checked

The platform's PSCL engine (`engines/R/16_engine_pscl.R`, which calls psrwe 3.2-2) against `pscl_reference()`
(`engines/R/17_reference_pscl.R`), a base-R implementation of the PS-integrated composite likelihood that uses no psrwe
code. Datasets `synthetic_pscl_{balanced, imbalanced, imbalanced_drift}_v1` × allocation `distance` /
`inverse_distance` × total_borrow A ∈ {0, 40, 150}; 5 PS strata, jackknife SE, Wald 95 %. Compared: p_control,
p_treatment and risk_difference (estimate, SE, both Wald limits), the per-stratum borrowed amount A_s and λ_s, and the
number of trimmed external controls. The per-stratum overlap coefficients are taken from psrwe and plugged into the
reference; separately, the reference's own kernel-density integration of the overlap must agree with psrwe's to 1e-3.

## Result (actual.json)

| quantity | max difference | tolerance |
|---|---|---|
| adapter vs reference, all numbers, 18 configurations | 1.1e-16 | 1e-12 |
| adapter vs the frozen reference values in expected.json | 4.3e-14 | 1e-12 |
| psrwe's overlap vs the reference's own integration | 7.6e-4 | 1e-3 |

The same comparison runs in the engines test suite (`engines/tests/testthat/test-pscl.R`, "psrwe matches the
independent implementation"); this folder freezes it with its inputs and reference values.

## Rerun

```
cd codebase/methods/B2_pscl/runs/1 && Rscript run.R      # about 5 seconds; R with psrwe and jsonlite
```
Expected values are frozen with R 4.5.1 (the version in engines/renv.lock) and psrwe 3.2.2. psrwe computes the overlap
with `density()`, whose grid changed in R 4.4: values frozen on R 4.3.3 differ by up to 0.056 in the inverse_distance
borrowed amounts at A = 150, so compare on R 4.4 or later.
