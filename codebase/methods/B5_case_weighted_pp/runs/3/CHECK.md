# B5 runs/3: Kwiatkowski et al. (2024) Section 3, 60 cells × 2,000 data sets

Result: partly reproduced. 119 of 191 checks with the authors' censoring count (the published code), 102 of 191 with
the last-row count. Neither count gives the paper's figures throughout.

Agrees (authors' count):
- the data: no borrowing and pooling at β3 = 0, 15 of 16 (Figure 3, high censoring, pooling 0.774 vs 0.814, 0.007
  over the limit); largest power at β3 = 0 with 100, 200, 50 external controls 0.859, 0.915, 0.799 (paper 0.86, 0.92,
  0.82);
- Figure 2, low censoring: transformed and discounted curves, type I error and power, 28 of 28 (last-row count 11).

Does not agree:
- Figure 2, high censoring, 16 of 28 (last-row count 24): away from β3 = 0 the transformed weights borrow more than in
  the paper, type I error 0.04–0.05 (paper 0.02) and power 0.81–0.86 (paper 0.73–0.78).
- Figure 3 (all external controls shifted), 33 of 54 (last-row count 24). Largest miss: discounted type I error at
  β3 = log 3, low censoring, 0.152 (paper 0.046).
- Figure 1, raw weights, 18 of 30 (last-row count 17). The median at β3 = 0 is 0.44 with the authors' count and 0.50
  with the last-row count (paper 0.50 and 0.49).
- Figure 1, discounted weights, 6 of 30. With t = 0.99 our discount switches borrowing off in 60 % of the data sets at
  β3 = 0 (median 0.17). The paper's discounted marks at β3 = 0 equal rotate3 of its raw-weight marks (10 % and 90 %: 0.27
  and 0.70), i.e. no discount.
- Text, treatment effect delayed 50 or 100 days: our largest power at β3 = 0 is 0.761 and 0.696 (pooling; paper 0.82
  and 0.77).

The supplement's settings are used as published, including idx_n = idx_a0_n = 1 (its comments give 20 and 5 as
defaults). 20 and 5 were not tried (100 times the computing).

Censoring count, same data and draws (transformed weights, β3 = 0, cells 4/11 and 46/53; authors / last row):

| | low censoring | high censoring |
|---|---|---|
| mean raw weight | 0.48 / 0.50 | 0.46 / 0.50 |
| power | 0.840 / 0.713 | 0.804 / 0.763 |
| type I error | 0.035 / 0.012 | 0.030 / 0.021 |
| mean log-HR under H0 | −0.015 / +0.035 | −0.016 / 0.000 |

No borrowing: power 0.720 / 0.741, type I error 0.030 / 0.025. Paper (Figure 2, transformed): power 0.826 / 0.782,
type I error 0.029 / 0.024. The guard never fired (0 of 240,000 fits).

Expected values (expected.json, `digitize.py`): Figures 2 and 3, transformed and discounted at the seven β3 of the
authors' grid and no borrowing and pooling at β3 = 0. Each point is read by eye, then snapped to the curve's pixels
(107 points, reading error 2 px); 14 points under another curve keep the eye reading (4 px); 5 off the panel are judged
one-sided; 2 where the curves are not drawn are left out. Figure 1: the 10/25/50/75/90 % marks at β3 = −log 3, 0, log 3
(the quantiles 02-full-sims.R stores), low censoring, H0 and H1 cells pooled. The points were checked by drawing them
over the figures. Text: the five largest-power numbers of Sections 3.4.1 and 3.4.2.

Pass rule: a rate agrees when |ours − paper| ≤ 3 √(p (1 − p)/10,000 + q (1 − q)/2,000 + e²), p the paper (10,000 data
sets per β3), q ours, e the reading error (0.005 for the text); a weight mark with sd²/R + sd²/10,000 + e², sd ours.

Files: `cells.csv` (per cell and count: rejection rates, MSE, mean log-HR, mean raw weight), `replicates.csv.gz` (one
row per data set and count), `actual.json` (`checks`: authors' count, `checks_last_row`).

Rerun: `sbatch run_cannon.slurm` (sim.R, 30 cores, about 2 h on Cannon), then `Rscript run.R`.
