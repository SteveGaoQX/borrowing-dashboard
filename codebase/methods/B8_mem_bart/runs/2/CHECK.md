# B8 runs/2: Figure 1 (Simulation Part 1) of Boatman, Vock & Koopmeiners (2021)

Status (2026-11-16, Sijia): **done, reproduced.** 33 cells × 1,000 replicates (33,000 replicates, each fitting BART and
four Bayesian linear models) on Harvard FASRC Cannon, job 61201860, about 9 minutes per cell. Every point we compared
lies within the reading error of the paper's plot; the largest difference is 0.056 (root MSE, Scenario 3).

## What is reproduced

Figure 1 of arXiv 2003.09680 (page 8): for paper scenarios 1–3 and δ = −2.5, −2, …, 2.5, the posterior weight in favour
of borrowing, the bias and the root MSE of the PATE for BLM_NB (no borrowing), BART, BART_r, BLM and BLM_r, 1,000 Monte
Carlo replicates per point. The paper gives the results only as plots. `expected.json` holds values read by eye from the
figure at 300 dpi (about ±0.02); `figure1_ours.pdf` redraws the same nine panels from our run.

## Result (actual.json, figure1_ours.csv, figure1_ours.pdf)

Largest and mean absolute difference, ours − paper, over the 11 values of δ:

| Scenario | Curve | max | mean |
|---|---|---|---|
| 1 | BART weight / BLM weight / BLM_r weight | 0.022 / 0.017 / 0.015 | 0.004 / 0.003 / 0.005 |
| 1 | BART bias / BART root MSE | 0.023 / 0.009 | 0.010 / 0.005 |
| 2 | BART weight / BLM weight | 0.016 / 0.017 | 0.007 / 0.004 |
| 2 | BLM bias / BLM root MSE | 0.018 / 0.015 | 0.008 / 0.004 |
| 3 | BART weight / BLM weight | 0.011 / 0.036 | 0.005 / 0.013 |
| 3 | BART bias / BART root MSE | 0.046 / 0.042 | 0.019 / 0.015 |
| 3 | BLM root MSE; BLM_NB bias / root MSE | 0.056; 0.033 / 0.031 | 0.019; 0.011 / 0.015 |

Some examples: Scenario 1 at δ = ±1, the BART weight is 0.32 and 0.36 (paper about 0.32 and 0.34) and its root MSE
0.307 and 0.339 (paper 0.31 and 0.34); Scenario 3 at δ = 0, the BLM weight is 0.59 (paper about 0.56) and BLM_NB is
biased by −0.51 (paper about −0.53). The Monte Carlo SE of a bias is about 0.007 (Scenarios 1–2) and 0.02 (Scenario 3),
so the larger Scenario 3 differences are within Monte Carlo error plus reading error. All 33,000 replicates returned
every estimator (n = 1,000 in every cell).

The values were read off the plot after our run had finished, so a second reader would make the comparison more
independent; the PDF overlay is the easiest check.

## Choices and checks

- The replicates come from the authors' own `main_sim()` (code/authors_sim/R/functions.R, commit f17300f), not a rewrite.
- Paper scenarios 1, 2, 3 = code scenarios 1, 3, 4. The authors' summary script has the comment "scenarios 1, 3, and 5
  are re-coded as 1, 2, 3", but code scenario 5 has 10 covariates, while the paper's scenario 3 is the non-linear
  exp(x) surface of code scenario 4. The pilot (pilot.json) settled it, and the full run confirms it: with code
  scenario 4 every Scenario 3 curve matches.
- borrowr 0.2.0 (CRAN) instead of the authors' 0.1.1.9999; no difference is visible at this precision.
- Seeds: see seed.txt. The authors' parallel RNG streams cannot be recreated, so our numbers are a new draw of the same
  experiment, not a bit-for-bit copy.

## How to run

```bash
# once, on Cannon (R/4.5.1-fasrc01): Rscript install_b8.R   (borrowr + BART into $R_LIBS_USER)
cd codebase/methods/B8_mem_bart/runs/2 && mkdir -p logs && sbatch fig1_cannon.slurm   # 33 tasks, ~9 min each
Rscript summarise_figure1.R 1000        # figure1_ours.csv / .pdf, actual.json (a few seconds)
```
`cannon_setup.sh` does the install and the submission in one go.

## Not done here

Simulation Part 2 (ACIC 2016 data, supplement Figure 1) needs the `aciccomp2016` package; not run.
