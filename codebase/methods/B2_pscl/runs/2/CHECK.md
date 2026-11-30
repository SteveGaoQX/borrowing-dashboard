# B2 runs/2: total_borrow = 0 is the current-only analysis (binary)

Status (2026-11-26, Sijia): **passed**, exact (difference 0).

## What is checked

Dataset `synthetic_pscl_imbalanced_v1`, 5 strata, A = 0. With no borrowing PSCL must reduce to the post-stratified
analysis of the current trial alone:

- p_control equals the crude current-control rate 22 / 50 = 0.44 (50 controls in 5 quantile strata of 10 each);
- the risk difference Σ w_s (pt_s − pc_s), w_s = n_s / n, and the binomial Wald SEs of the risk difference and the
  control rate, computed by hand from the strata psrwe assigned;
- realised borrowing 0 and A_s = 0 in every stratum;
- flipping every external outcome (y → 1 − y) leaves the A = 0 result unchanged, and does change the A = 50 result
  (so the invariance is not an accident of the data).

## Result (actual.json)

| quantity | adapter | by hand |
|---|---|---|
| p_control | 0.44 | 0.44 |
| p_control SE | 0.068118 | 0.068118 |
| risk difference | 0.097422 | 0.097422 |
| risk difference SE | 0.086338 | 0.086338 |

Largest difference 0 (tolerance 1e-14). Flipped external outcomes: unchanged at A = 0, changed at A = 50.

## Rerun

```
cd codebase/methods/B2_pscl/runs/2 && Rscript run.R
```
