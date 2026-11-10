# Run 1: binary_calibrated.R against main text Table 2 of Jiang, Nie & Yuan (2023)

Setting: n_h = 100, n_c = 40, n_t = 80, theta_c = 0.4, delta = 0.24; logistic q1 = 0.9, q2 = 0.1; step at the 0.91 quantile; Beta(0.1, 0.1) priors.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged. Command, from the checkout root:

```
source rockfish/env.sh; R_LIBS=<a library with LaplacesDemon, msm, nph (and R2jags + JAGS for the multiple-history script)> Rscript codebase/methods/A8_elastic_prior/code/binary_calibrated.R
```

`expected.csv` holds the paper's cells; the `actual_*.csv` files are the script's result table. Scenario 1 has 10,000 trials, the others 1,000, as in the paper. Tolerance on a rejection rate (runs/README.md): |ours - paper| <= 3 x sqrt(2 p (1 - p) / N) with p the paper's value, i.e. three Monte Carlo standard errors of the difference of two independent runs. The PESS is listed but not judged: the scripts keep only its mean.

## calibrated cutoffs (the script as committed)

Cutoffs: cutoff_ep1 = 0.942005, cutoff_ep2 = 0.944305. R version 4.4.1, 139 s on one core.

| scenario | EP1 paper | EP1 ours | diff | tol | | EP2 paper | EP2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.04 (92.4) | 5.04 (92.65) | +0.00 | 0.93 | ok | 4.97 (92.4) | 5.02 (92.62) | +0.05 | 0.92 | ok |
| 2 | 91.3 (92.4) | 91.30 (92.42) | +0.00 | 3.78 | ok | 90.8 (92.4) | 91.00 (92.40) | +0.20 | 3.88 | ok |
| 3 | 80.6 (86.1) | 80.60 (86.13) | +0.00 | 5.31 | ok | 80.9 (86) | 80.90 (86.00) | +0.00 | 5.27 | ok |
| 4 | 88 (90.1) | 88.00 (90.06) | +0.00 | 4.36 | ok | 87.3 (89.7) | 87.30 (89.70) | +0.00 | 4.47 | ok |
| 5 | 10.3 (6.6) | 10.30 (6.60) | +0.00 | 4.08 | ok | 6.5 (3.1) | 6.70 (3.10) | +0.20 | 3.31 | ok |
| 6 | 7 (1.8) | 7.00 (1.81) | +0.00 | 3.42 | ok | 6 (0.2) | 6.20 (0.20) | +0.20 | 3.19 | ok |
| 7 | 48.4 (22) | 48.40 (21.98) | +0.00 | 6.70 | ok | 46 (21.2) | 46.20 (21.20) | +0.20 | 6.69 | ok |
| 8 | 67.6 (22) | 67.60 (21.98) | +0.00 | 6.28 | ok | 65.9 (21.2) | 66.10 (21.20) | +0.20 | 6.36 | ok |

Result: all 16 rejection rates within tolerance; largest difference 0.20 points.
## Notes

- The cutoffs are calibrated by the script on 10,000 null trials with their own seeds (the source cutoff is not in the script).
- The logistic version floors g at 0.01, as the source does; the paper's formula has no floor.
- Verdict: all 16 rejection rates within tolerance.
