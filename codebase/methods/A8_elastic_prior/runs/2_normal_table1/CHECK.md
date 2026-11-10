# Run 2: normal_optimized.R against main text Table 1 of Jiang, Nie & Yuan (2023)

Setting: n_h = 50, n_c = 25, n_t = 50, sigma = 1, theta_c = 1, delta = 1; logistic q1 = 0.95, q2 = 0.02; step at the 0.987 quantile.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged. Command, from the checkout root:

```
source rockfish/env.sh; R_LIBS=<a library with LaplacesDemon, msm, nph (and R2jags + JAGS for the multiple-history script)> Rscript codebase/methods/A8_elastic_prior/code/normal_optimized.R
```

`expected.csv` holds the paper's cells; the `actual_*.csv` files are the script's result table. Scenario 1 has 10,000 trials, the others 1,000, as in the paper. Tolerance on a rejection rate (runs/README.md): |ours - paper| <= 3 x sqrt(2 p (1 - p) / N) with p the paper's value, i.e. three Monte Carlo standard errors of the difference of two independent runs. The PESS is listed but not judged: the scripts keep only its mean.

## source cutoff 0.918 (the script as committed)

Cutoffs: cutoff = 0.918. R version 4.4.1, 141 s on one core.

| scenario | EP1 paper | EP1 ours | diff | tol | | EP2 paper | EP2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.06 (48.9) | 5.06 (49.05) | +0.00 | 0.93 | ok | 5.17 (49.2) | 5.02 (49.32) | -0.15 | 0.94 | ok |
| 2 | 93.4 (48.9) | 93.40 (48.88) | +0.00 | 3.33 | ok | 93.6 (49.2) | 93.60 (49.20) | +0.00 | 3.28 | ok |
| 3 | 94.6 (48.3) | 94.60 (48.28) | +0.00 | 3.03 | ok | 95 (48.8) | 95.10 (48.80) | +0.10 | 2.92 | ok |
| 4 | 86 (48.1) | 86.00 (48.14) | +0.00 | 4.66 | ok | 86.3 (48.8) | 86.00 (48.75) | -0.30 | 4.61 | ok |
| 5 | 7.7 (0.3) | 7.70 (0.31) | +0.00 | 3.58 | ok | 7.3 (0.4) | 7.20 (0.35) | -0.10 | 3.49 | ok |
| 6 | 7.1 (0) | 7.10 (0.00) | +0.00 | 3.45 | ok | 7 (0) | 6.90 (0.00) | -0.10 | 3.42 | ok |
| 7 | 72.3 (0.2) | 72.30 (0.24) | +0.00 | 6.00 | ok | 72.6 (0.4) | 72.40 (0.35) | -0.20 | 5.98 | ok |
| 8 | 72.3 (0) | 72.30 (0.00) | +0.00 | 6.00 | ok | 72.6 (0) | 72.40 (0.00) | -0.20 | 5.98 | ok |

Result: all 16 rejection rates within tolerance; largest difference 0.30 points.
## Notes

- The script keeps the source's cutoff 0.918 and its variance update nc*var(xc) (the residual sum of squares is (nc-1)*var(xc)); with it all 16 rejection rates are within tolerance and EP1 equals the printed rates (the original code is not in the repository, so whether the authors used it cannot be confirmed here).
- Scenarios 3 to 8 shift the baseline historical sample; the source supplied scenarios 1 and 2.
- Verdict: all 16 rejection rates within tolerance.
