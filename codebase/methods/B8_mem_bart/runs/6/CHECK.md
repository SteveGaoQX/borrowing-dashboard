# B8 runs/6: Figure 2 (Simulation Part 2, ACIC 2016) of Boatman, Vock & Koopmeiners

Verdict (actual.json `verdict`, `pass`): **reproduced, `pass: true`**. Both criteria of expected.json are met: 50 of 50
box-plot statistics agree with the paper (largest |z| 1.09, limit 3), and all 3,850 replicates of the 77 scenarios return
all five estimates.

## What is reproduced

Figure 2 of arXiv 2003.09680 (page 9) shows box plots, over the 77 ACIC 2016 data-generating scenarios, of the bias and
root MSE of the PATE at δ = 0, each scenario a mean of 50 replicates. Five estimators: BART_NB, BART, BART_log2r,
BART_r2, BLM_r.

How it was run:
- every replicate comes from the authors' `acic_sim()` (code/authors_sim, unedited);
- 77 × 50 = 3850 replicates on Harvard FASRC Cannon (job 64621799, one task per scenario);
- 0 replicates failed and no estimate is missing;
- on average 18 s per replicate.

The paper's box statistics (whisker ends, hinges, median) were read from the figure's image with `read_figure2.py`
(`expected.json`), with a reading error of 0.006.

## Result (actual.json, acic_per_scenario.csv)

Hinges and median (Q1 / median / Q3), ours and the paper's:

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

- **Hinges and medians:** every one is within 0.014 of the paper's.
- **Whisker ends:** they rest on single scenarios. The largest difference is the upper whisker of the BART_log2r bias,
  0.167 against 0.128, which is z = 1.09.
- **Monte Carlo SE:** from bootstrapping the replicates within each scenario, the SE of a hinge or median is
  0.006–0.024.
- **Agreement criterion:** |ours − paper| ≤ 3 √(2 SE² + 0.006²). All 50 statistics meet it.

## How to run

```bash
# on Cannon (R/4.5.1-fasrc01), from a bundle of codebase/methods/B8_mem_bart/{code,runs/6}:
bash -l codebase/methods/B8_mem_bart/runs/6/cannon_setup.sh      # installs aciccomp2016 etc., submits 77 tasks (~15-25 min each)
# afterwards, with the results/ folder here:
Rscript summarise_acic.R results                                  # actual.json, acic_per_scenario.csv (about 1 min)
```
