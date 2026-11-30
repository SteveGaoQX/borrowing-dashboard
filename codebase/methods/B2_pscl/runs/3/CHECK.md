# B2 runs/3: one stratum is the pooled composite likelihood (binary)

Result: passed, exact (difference 0, tolerance 1e-14).

Dataset `synthetic_pscl_balanced_v1`, one stratum, A = 40. psrwe keeps the external controls whose PS lies in
(min, max] of the current controls' PS. With one stratum the closed form is
p_control = (Σ y_current controls + A · mean y_retained) / (n_current controls + A).

| quantity | adapter | closed form |
|---|---|---|
| retained external controls | 270 | 270 (of 300) |
| realised borrowing | 40 | 40 |
| p_control | 0.368313 | 0.368313 |
| p_treatment | 0.5 | 0.5 |
| risk difference | 0.131687 | 0.131687 |

Rerun: `cd codebase/methods/B2_pscl/runs/3 && Rscript run.R`
