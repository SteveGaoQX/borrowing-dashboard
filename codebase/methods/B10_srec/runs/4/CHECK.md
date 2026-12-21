# B10 runs/4: Figures 1 and 2 of Gao et al. (ICML 2025), survival, Settings One–Three

Status (2026-11-16, Sijia): **done, Figures 1 and 2, 500 replicates in all 15 cells.** Figure 1 (point estimates): 7,500
srEC_Surv fits, Harvard FASRC Cannon job 61192538, about 20 minutes. Figure 2 (95% Wald intervals with a B = 50 bootstrap
SE): 382,500 fits, job 61219736 (480 tasks), about an hour once it started. Result: partly reproduced. The pattern of both
figures holds in all three settings and Setting Three matches best; the misses come from Setting Two's ACW bias and the
AIPW / selective SE in Setting One.

actual.json: `pass` false, 86/135 numbers of Figure 1 within reading error + 2 MC SE (0.1 on the ×10 scale);
actual_figure2.json: `pass` false, 104/135 of Figure 2 (0.02). Most misses are the two gaps below:
Setting Two ACW (bias 1.74–2.01 vs about 2.4, coverage 0.18–0.36 vs 0.03–0.10) and the AIPW / selective SE in Setting
One (too large at small N0, still 0.2–0.3 above the plot at N0 200–300). `verdict.py` lists every miss with its gap.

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

## Figure 1 result (500 replicates, actual.json, figure1_comparison.csv)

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

## Figure 2 result (500 replicates × B = 50, actual_figure2.json, figure2_comparison.csv)

Figure 2 of the paper (page 14) shows the type I error, the coverage of 95% Wald intervals and the power, with the SE
from a bootstrap of size 50. `expected_figure2.json` holds values read off the plot at 400 dpi (about ±0.02).

How the three quantities are defined here (the paper does not spell this out):

- **Bootstrap**: each replicate's trial and external controls are resampled separately (each keeps its size), and the
  whole `srEC_Surv` fit, selection included, is redone 50 times. The SE is the SD of the 50 estimates. 1 of the 375,000
  bootstrap fits failed; that replicate uses the remaining 49.
- **Type I error = 1 − coverage**, i.e. rejection of H0: θ = true θ. In every one of the 45 points of the paper's plot the
  type I error and the coverage add up to 1 within the reading error, so this is what the paper plots.
- **Power** "for detecting θ > −0.3" (page 13): two-sided test of θ = −0.3 at 5%. This matches the plot best (mean
  absolute difference 0.022, against 0.027 for the one-sided test; a test against 0 does not match at all, 0.13–0.98
  against 0.42–1.0). All three versions are in figure2_comparison.csv.

Ours / paper, N0 = 50 → 400:

| Setting | Estimator | Coverage | Power | Verdict |
|---|---|---|---|---|
| One | ACW | 0.91–0.94 / 0.92–0.98 | 0.99 / 0.99–1.00 | matches |
| One | AIPW, selective | 0.90–0.95 / 0.91–0.99 | AIPW 0.66 → 0.98 / 0.64 → 0.98; selective 0.71 → 0.99 / 0.77 → 0.99 | matches; selective more powerful than AIPW at small N0, as in the paper |
| Two | ACW | 0.18–0.36 / 0.03–0.10 | 1.00 / 1.00 | badly under-covers, as in the paper, but less so (gap 2 again) |
| Two | AIPW, selective | 0.90–0.93 / 0.85–0.98 | AIPW 0.41 → 0.93 / 0.45 → 0.96; selective 0.42 → 0.93 / 0.42 → 0.95 | matches within 0.06–0.07 |
| Three | ACW | 0.67–0.79 / 0.68–0.82 | 1.00 / 1.00 | matches |
| Three | AIPW, selective | 0.91–0.95 / 0.87–0.96 | AIPW 0.71 → 0.98 / 0.62 → 0.98; selective 0.74 → 0.99 / 0.72 → 0.98 | matches; largest gap 0.09 (AIPW power, N0 = 50) |

The Monte Carlo SE of a coverage near 0.95 is about 0.01 with 500 replicates, so differences of 0.03–0.06 are partly
reading error and partly real. One real difference: the coverage of AIPW and the selective estimator is a little below
0.95 at every N0 (0.90–0.95), because the 50-draw bootstrap SE is smaller than the Monte Carlo SD (median ratio 0.88 for
AIPW, 0.93 for selective). The paper's coverages for these two estimators are also below 0.95 at small N0 in Setting Two.
The conclusions of the paper all hold: ACW controls the type I error only in Setting One; the selective estimator keeps
the type I error near the trial-only AIPW's in every setting, and its power is higher than AIPW's at small N0 in
Settings One and Three and the same as AIPW's in Setting Two (within Monte Carlo error).

## How to run

```bash
# once: the package and its dependencies
R CMD INSTALL codebase/packages/SelectiveIntegrative_Gaochenyin
Rscript -e 'install.packages(c("glmnet", "BB", "caret", "survival", "jsonlite"))'
# the run: all cores but one; finished (setting, N0) cells are saved in results/ and skipped on a restart
Rscript codebase/methods/B10_srec/runs/4/run_figure1.R 500
# or on Cannon, one array task per cell: sbatch fig1_cannon.slurm (16 cores each), then copy results/ back
Rscript codebase/methods/B10_srec/runs/4/summarise_figure1.R 500   # writes figure1_comparison.csv and actual.json
# Figure 2: 480 tasks (15 cells x 32 chunks of 16 replicates), each replicate with its Figure 1 seed plus a bootstrap stream
sbatch fig2_cannon.slurm                                            # on Cannon, from the runs/4 folder; results_fig2/
Rscript codebase/methods/B10_srec/runs/4/consolidate_figure2.R 500 50  # one file per (setting, N0) cell, in chunk order
Rscript codebase/methods/B10_srec/runs/4/summarise_figure2.R 500 50 # writes figure2_comparison.csv and actual_figure2.json
python3 verdict.py                                                  # (in runs/4) pass / verdict over every plotted number
```

## Not done here

The Biometrika paper (continuous, runs/3) cannot be reproduced: its simulation is a plasmode built on a non-public oncology
trial and Flatiron Health data, and its results are only plotted. The paper's other two estimators in Figures 1–2
(TransCox and psrwe) are not run; `srEC_Surv` does not provide them.
