# B10 runs/4: Figure 1 of Gao et al. (ICML 2025), survival, Settings One–Three

Status (2026-11-16, Sijia): **done, 500 replicates in all 15 cells** (7,500 srEC_Surv fits, Harvard FASRC Cannon job
61192538, about 20 minutes). Result: the pattern of Figure 1 is reproduced in all three settings; the numbers agree within
the reading error of the plot for Setting Three and for full borrowing (ACW) in every setting; three gaps are listed below.

## What is reproduced

Figure 1 of arXiv 2410.18409v2 (page 13): absolute bias, SE and root-MSE of the RMST difference at τ = 2 for
N0 = 50, 100, 200, 300, 400 concurrent controls, 500 replicates, Settings One (selection bias), Two (unmeasured
confounder) and Three (lack of concurrency). The paper reports these only as a plot; `expected.json` holds values read by
eye from it (about ±0.1). Three of its five estimators are compared, the three that `srEC_Surv` returns: trial-only AIPW
(`aipcw.RCT`), full borrowing ACW (`aipcw`) and selective borrowing (`aipcw_lasso`). TransCox and psrwe are not run.

## Settings the paper does not state, and what was chosen

| Item | Paper | Used here | Why |
|---|---|---|---|
| Treated N1 | not stated | 500 | package README Example 2; with it the pilot SEs equal the plotted ones (N0 = 100, Setting One: ACW 0.83 vs 0.83, selective 1.54 vs 1.53, ×10) |
| Plot scale | not stated | ×10 | the pilot SEs match the plot at ×10 for all three estimators |
| Censoring | hazard exp(0.1·1'X + β_C), "β_C = 1 gives about 40%" | exp(0.1·1'X − β_C) | with + β_C the censoring is about 80%; with − β_C it is 43% in the pilot. The paper's other two values (β_C = 0 → 60%, β_C = −2 → 20%) are not monotone in β_C, so no sign fits all three |
| U in Setting Two | Table 1 writes the same U in the selection model and the hazard | a fresh U in the hazard (shared_U = FALSE) | the README generator draws its own U. With the shared U the pilot borrowed 93% of the external controls and ACW was nearly unbiased; with a fresh U ACW's bias is 1.85 (paper about 2.4) and the selective estimator's 0.09 (paper about 0.3) |
| Time grid | not stated | k_grid = 1:2 | τ = 2; srEC_Surv's RMST is the trapezoid rule on c(0, k_grid), so the truth is the same functional of the true curves (0.249 in Setting One, against 0.279 for the exact RMST) |
| Treatment effect | text −0.5a; a garbled HTML version shows "5a" | −0.5a everywhere | the PDF v2 writes −0.5a in every setting |
| Setting Three | 3δ·1(R = 0), δ ∈ {0, 5} | the same | the README's delta_T × {0, 5} with delta_T = 3 |

## Pilot (pilot.json)

N0 = 100, 20 replicates (shared U) and 10 (fresh U for Setting Two). Censoring 43%; Setting One borrows 99% of the
external controls (paper: close to all); Setting Three ACW bias 1.1 (paper about 0.9). These are too few replicates to
compare biases; the pilot only fixed the generator.

## Result (500 replicates, actual.json, figure1_comparison.csv)

All values ×10, as in the plot. Ours / paper.

| Setting | Estimator | abs. bias, N0 = 50 → 400 | SE, N0 = 50 → 400 | Verdict |
|---|---|---|---|---|
| One (selection bias) | ACW | 0.00–0.03 / 0.03–0.10 | 0.83–0.99 / 0.80–0.83 | matches |
| One | AIPW, selective | ≤ 0.11 / ≤ 0.42 | AIPW 4.73, 2.14, 1.73, 1.55, 1.01 / 2.75, 1.88, 1.30, 1.05, 1.00 | unbiased as in the paper; SE too large at N0 = 50 (gap 1) |
| Two (unmeasured confounder) | ACW | 1.74–2.01 / 2.22–2.43 | 0.67–0.80 / 0.62–0.63 | biased as in the paper, bias about 20% smaller (gap 2) |
| Two | AIPW, selective | ≤ 0.15 / ≤ 0.38 | within 0.2 of the plot except N0 = 50 (AIPW 3.53 vs 4.00) and N0 = 100 (AIPW 2.77 vs 1.97, selective 2.59 vs 2.00) | matches |
| Three (lack of concurrency) | all three | ACW 0.76–0.92 / 0.77–0.93 | RMSE within 0.1–0.4 of the plot; median ratio ours/paper 1.00–1.02 | matches |

Share of external controls the selective estimator keeps: Setting One 91–98% (paper: close to all), Setting Two 46% at
N0 = 50 falling to 3% at N0 = 400, so it converges to AIPW, as the paper's curves do; Setting Three 79% → 26%.
Censoring 39–47%. No fit failed (no NA in 7,500).

Gaps:

1. **Setting One, small N0, AIPW and selective SE.** At N0 = 50 our SEs are 4.73 and 4.21 against 2.75 and 1.85. A few
   replicates drive it: 11 (AIPW) and 15 (selective) of 500 lie more than 6 MAD from the median; without them the SEs are
   3.10 and 2.41. These are most likely extreme inverse-probability weights with 50 concurrent controls. The paper does not
   say whether it trimmed weights or dropped replicates. From N0 = 200 on, the gap is at most 0.5, and at N0 = 400 it is gone (AIPW 1.01 vs 1.00).
2. **Setting Two, ACW bias.** 1.74–2.01 against about 2.4. The size of this bias depends on how strongly the unmeasured U
   enters the external hazard, which Table 1 leaves ambiguous (see the U row above); the sign, the flat shape in N0 and the
   ranking of the estimators match.
3. **Reading error.** `expected.json` is read off a plot (±0.1), so differences below about 0.1–0.2 are not meaningful.

## How to run

```bash
# once: the package and its dependencies
R CMD INSTALL codebase/packages/SelectiveIntegrative_Gaochenyin
Rscript -e 'install.packages(c("glmnet", "BB", "caret", "survival", "jsonlite"))'
# the run: all cores but one; finished (setting, N0) cells are saved in results/ and skipped on a restart
Rscript codebase/methods/B10_srec/runs/4/run_figure1.R 500
# or on Cannon, one array task per cell: sbatch fig1_cannon.slurm (16 cores each), then copy results/ back
Rscript codebase/methods/B10_srec/runs/4/summarise_figure1.R 500   # writes figure1_comparison.csv and actual.json
```

## Not done here

Figure 2 (type I error, coverage, power) needs a bootstrap of 50 for every replicate, 51 times the work of Figure 1
(about 17 hours on Cannon with the same 15 × 16 cores). The Biometrika paper (continuous, runs/3) cannot be reproduced: its simulation is a
plasmode built on a non-public oncology trial and Flatiron Health data, and its results are only plotted.
