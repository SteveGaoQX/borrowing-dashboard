# B9 runs/3: Tan et al. (2022) Section 3, 64 cells × 5,000 data sets

Result: reproduced, 195 of 195 checks. With the chosen code and c = 8.25:
- two-step power at HR_exp 0.78 without bias 0.885 (paper 0.885); no borrowing 0.749 (paper 0.741);
- maximum type I error 0.098 at HR_RWD 1.3 (paper 0.097);
- all 192 points read from Figures 2a (events borrowed), 2b (type I error) and 3 (c = 6, 8, 12) agree. The largest
  difference is 0.69 of its limit.

Data (dgp.R) follow Web Appendix C.1: 450 experimental, 225 trial controls and 375 external controls,
(450 − 225) / 0.6 with 0.6 the expected weight. The analysis is when trial events + 0.6 × external events reach
655. c = 8.25 is from Table C.1.

The figures are read by `digitize.py` (each curve by its colour, axes from the grid lines, reading error 3 px), and the
points were checked by drawing them over the figures. 16 end points that fall in a gap of a dashed line are left out.

Pass rule (expected.json): a rate agrees when |ours − paper| ≤ 3 √(p (1 − p)/1000 + q (1 − q)/5000 + e²), with p the
paper's value, q ours and e the reading error. Events borrowed are judged the same way, using our per-replicate SD.

Files: `cells.csv` (one row per cell: rejection rates for c = 8.25, 6, 8, 12 and no borrowing, events borrowed),
`actual.json` (all 195 checks).

Rerun: `cd codebase/methods/B9_tan_two_step/runs/3 && Rscript run.R` (about 15 CPU minutes; `run_cannon.sh` runs
runs/1–3 on 8 cores, 97 s for this run)
