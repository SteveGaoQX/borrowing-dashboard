# B8 runs/6: Figure 2 (Simulation Part 2, ACIC 2016) of Boatman, Vock & Koopmeiners

Result: reproduced, 51 of 51 checks: 50 of 50 box-plot statistics agree with the paper (largest |z| 1.09, limit 3), and
all 3,850 replicates return all five estimates. Every hinge and median is within 0.014 of the paper's.

Figure 2 of arXiv 2003.09680 (page 9): box plots over the 77 ACIC 2016 scenarios of the bias and root MSE of the PATE
at δ = 0, each scenario a mean of 50 replicates; estimators BART_NB, BART, BART_log2r, BART_r2, BLM_r. Every replicate
from the authors' `acic_sim()` (unedited), 77 × 50 on Cannon (job 64621799), 0 failed, about 18 s each. The paper's
box statistics were read from the image with `read_figure2.py` (reading error 0.006). A statistic agrees when
|ours − paper| ≤ 3 √(2 SE² + 0.006²), with SE from bootstrapping the replicates within each scenario (0.006–0.024 for
hinges and medians).

Q1 / median / Q3, ours and the paper's:

| bias | ours | paper |
|---|---|---|
| BART_NB | -0.032 / 0.030 / 0.067 | -0.030 / 0.034 / 0.073 |
| BART | 0.000 / 0.030 / 0.062 | 0.002 / 0.034 / 0.071 |
| BART_log2r | -0.005 / 0.029 / 0.066 | 0.005 / 0.034 / 0.073 |
| BART_r2 | -0.012 / 0.029 / 0.065 | -0.009 / 0.034 / 0.068 |
| BLM_r | 0.073 / 0.193 / 0.314 | 0.087 / 0.184 / 0.314 |

| root MSE | ours | paper |
|---|---|---|
| BART_NB | 0.336 / 0.387 / 0.451 | 0.340 / 0.398 / 0.449 |
| BART | 0.243 / 0.278 / 0.352 | 0.243 / 0.281 / 0.344 |
| BART_log2r | 0.246 / 0.285 / 0.360 | 0.243 / 0.284 / 0.367 |
| BART_r2 | 0.280 / 0.315 / 0.397 | 0.285 / 0.318 / 0.399 |
| BLM_r | 0.687 / 0.805 / 0.955 | 0.680 / 0.801 / 0.969 |

The whisker ends rest on single scenarios; the largest difference is the upper whisker of the BART_log2r bias, 0.167
against 0.128 (z 1.09).

Rerun:
```bash
# on Cannon (R/4.5.1-fasrc01), from a bundle of codebase/methods/B8_mem_bart/{code,runs/6}:
bash -l codebase/methods/B8_mem_bart/runs/6/cannon_setup.sh      # installs, submits 77 tasks (~15-25 min each)
Rscript summarise_acic.R results                                  # actual.json, acic_per_scenario.csv
```
