# B2 runs/3: one stratum is the pooled composite likelihood (binary)

Status (2026-11-26, Sijia): **passed**, exact (difference 0).

## What is checked

Dataset `synthetic_pscl_balanced_v1`, n_strata = 1, A = 40. psrwe keeps the external controls whose PS (logistic
regression of trial membership on the covariates) lies in (min, max] of the current controls' PS. With a single
stratum all of A goes to it and the composite likelihood gives the closed form
p_control = (Σ y_current controls + A · mean y_retained) / (n_current controls + A); p_treatment is the current treated
rate and the risk difference their difference.

## Result (actual.json)

| quantity | adapter | closed form |
|---|---|---|
| retained external controls | 270 | 270 (of 300) |
| realised borrowing | 40 | 40 |
| p_control | 0.368313 | 0.368313 |
| p_treatment | 0.5 | 0.5 |
| risk difference | 0.131687 | 0.131687 |

Largest difference 0 (tolerance 1e-14).

## Rerun

```
cd codebase/methods/B2_pscl/runs/3 && Rscript run.R
```
