# B10 runs/5: srEC (continuous) against the paper's formulas, and the selection in repeated simulation

Status (2026-12-02, Sijia): **done, partly passed (10/14).** Run on Harvard Cannon, R 4.5.1 (`run_cannon.sh`,
`versions.txt`); R 4.3.3 gave the same numbers to 1e-12. `python3 summarise.py` writes actual.json with every check.

**Conclusion: srEC's estimates follow the paper and the selective estimate is unbiased, but its SE is too small
(coverage 0.76–0.81). The cause is one term: `estimate_hc` uses 1 where the paper's Eq. (4) has pr(b̃ = 0 | X); with
that term back, ACW.final covers 0.918, 0.948 and 0.926 in the three scenarios (ACW.lasso 0.932, 0.948, 0.932). The selection keeps about 5 of 300 ECs, so here it gains nothing over AIPW.**

The Biometrika simulation cannot be rerun (runs/3), so the code is checked against the formulas of Gao et al. (2025,
arXiv 2306.16642v2) and against simulated data with known truth: trial 300 (2:1), 300 ECs with X1 shifted by 0.3,
linear outcome, ATE 1, `srEC(method = "glm")`; no biased ECs, 30% at +2, 30% at +0.5; 500 replicates each.

## 1. Formulas (check_formulas.R, 40 data sets)

AIPW and ACW (Eq. 2), written here from the paper, equal srEC's to 2.2e-16 and 1.2e-11. The only difference is r:
the paper (Remark 1) uses the ratio of residual variances, srEC the ratio of fitted-value variances. Without biased ECs
both are about 1; with 30% at +2 the paper's r is 0.43 and srEC's 1.01 (medians), so full-borrowing ACW is biased
−0.32 with the paper's r and −0.43 with srEC's.

## 2. Selection and coverage (selection_sim.R)

| scenario | ECs kept (of 300) | unbiased kept | biased kept | ACW.final bias | emp. SD | mean SE | coverage | AIPW coverage |
|---|---|---|---|---|---|---|---|---|
| none | 4.8 | 1.6% | – | 0.011 | 0.132 | 0.083 | 0.756 | 0.930 |
| +2 | 7.7 | 3.3% | 0.7% | 0.003 | 0.116 | 0.079 | 0.806 | 0.958 |
| +0.5 | 5.2 | 1.8% | 1.7% | −0.006 | 0.129 | 0.081 | 0.768 | 0.944 |

+2 is detected, +0.5 is not. With so few ECs kept, ACW.final is nearly AIPW (correlation 0.999). The four misses:
ACW.final coverage in all three scenarios, and AIPW in "none" (0.930, limit 0.9305).

## 3. Why the SE is too small (r_post.R, paper_variants.R)

Eq. (4) divides the residual weights by q(1 − π) + r_b pr(b̃ = 0 | X). `estimate_hc` puts 1 there for trial rows; the
estimate of pr(b̃ = 0) is in the code but commented out (`srEC_Surv` does estimate it). With 5 of 300 ECs kept the
trial-control residuals keep only 16–26% of their AIPW weight, so the influence-function SE misses most of the error of
the fitted μ0. By hand: SE² ≈ 0.0150 − 0.010 + 0.25² × 0.010, SE ≈ 0.075; observed 0.075.

Check: with pr(b̃ = 0) put back (share of ECs kept; same data and seeds), Eq. (4)'s estimate (ACW.lasso) covers 0.932,
0.948, 0.932, inside the limits; the package 0.756, 0.806, 0.768.

## 4. Other differences from the paper (small here)

| | code | effect here |
|---|---|---|
| lasso response | residual Y − μ̂0(X), paper b̂ = μ̂0E(X) − μ̂0(X) | with the paper's b̂ still 5–19 ECs kept |
| one EC kept | missing `drop = FALSE`, r becomes 0 | falls back to AIPW (coverage 0.93–1.00) |
| cov(AIPW, ACW.lasso) | not computed (`matrix()` recycles) | fixed: coverage 0.75–0.77, no change (final_se_check.R) |
| ACW.final | inverse-variance mix of AIPW and ACW.lasso | not in the paper (it combines across sources only) |
| matching step | Algorithm 1 step 4 missing | never applies here |
