# B2 runs/1: PSCL adapter against an independent implementation (binary)

Result: passed. In 18 configurations every compared number is within 1e-12 of the reference (largest 1.1e-16).

The platform engine (`engines/R/16_engine_pscl.R`, calls psrwe 3.2-2) against `pscl_reference()`
(`engines/R/17_reference_pscl.R`, base R, no psrwe code). Datasets `synthetic_pscl_{balanced, imbalanced,
imbalanced_drift}_v1` × allocation `distance` / `inverse_distance` × A ∈ {0, 40, 150}; 5 strata, jackknife SE, Wald 95 %.
Compared: p_control, p_treatment and risk difference (estimate, SE, limits), A_s, λ_s and the number trimmed. psrwe's
overlap coefficients are plugged into the reference; separately the reference's own overlap integration has to match
psrwe's to 1e-3.

| quantity | max difference | tolerance |
|---|---|---|
| adapter vs reference, 18 configurations | 1.1e-16 | 1e-12 |
| adapter vs the frozen values in expected.json | 4.3e-14 | 1e-12 |
| psrwe's overlap vs the reference's integration | 7.6e-4 | 1e-3 |

The same comparison is in `engines/tests/testthat/test-pscl.R`.

Rerun: `cd codebase/methods/B2_pscl/runs/1 && Rscript run.R` (about 5 seconds)
