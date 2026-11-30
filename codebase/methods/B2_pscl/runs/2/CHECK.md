# B2 runs/2: total_borrow = 0 is the current-only analysis (binary)

Result: passed, exact (difference 0, tolerance 1e-14).

With A = 0 PSCL has to reduce to the post-stratified analysis of the current trial. Dataset
`synthetic_pscl_imbalanced_v1`, 5 strata. By hand from the strata psrwe assigned: p_control = 22 / 50, the risk
difference Σ w_s (pt_s − pc_s) with w_s = n_s / n, and binomial Wald SEs.

| quantity | adapter | by hand |
|---|---|---|
| p_control | 0.44 | 0.44 |
| p_control SE | 0.068118 | 0.068118 |
| risk difference | 0.097422 | 0.097422 |
| risk difference SE | 0.086338 | 0.086338 |

Realised borrowing and every A_s are 0. Flipping every external outcome leaves the A = 0 result unchanged and changes
the A = 50 result.

Rerun: `cd codebase/methods/B2_pscl/runs/2 && Rscript run.R`
