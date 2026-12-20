# B8 runs/2: Figure 1 (Simulation Part 1) of Boatman, Vock & Koopmeiners (2021)

Result: reproduced, 176 of 176 points read from Figure 1 agree. A point agrees when |ours − paper| ≤ 3 √(2 MCSE² +
reading error²), with reading error 0.02 for weights and 0.03 for bias and root MSE. The largest difference is 0.056
(root MSE, Scenario 3, BLM, δ = 1; the limit at that point is 0.120).

Figure 1 of arXiv 2003.09680 (page 8): for scenarios 1–3 and δ = −2.5 … 2.5, the posterior weight for borrowing, the
bias and the root MSE of the PATE for BLM_NB, BART, BART_r, BLM and BLM_r, 1,000 replicates per point. The paper only
plots them; `expected.json` has values read from the figure at 300 dpi, and `figure1_ours.pdf` redraws the panels from
our run. 33 cells × 1,000 replicates on Cannon (job 61201860), every estimator returned in every replicate.

Largest and mean |ours − paper| over the 11 values of δ:

| Scenario | Curve | max | mean |
|---|---|---|---|
| 1 | BART / BLM / BLM_r weight | 0.022 / 0.017 / 0.015 | 0.004 / 0.003 / 0.005 |
| 1 | BART bias / root MSE | 0.023 / 0.009 | 0.010 / 0.005 |
| 2 | BART / BLM weight | 0.016 / 0.017 | 0.007 / 0.004 |
| 2 | BLM bias / root MSE | 0.018 / 0.015 | 0.008 / 0.004 |
| 3 | BART / BLM weight | 0.011 / 0.036 | 0.005 / 0.013 |
| 3 | BART bias / root MSE | 0.046 / 0.042 | 0.019 / 0.015 |
| 3 | BLM root MSE; BLM_NB bias / root MSE | 0.056; 0.033 / 0.031 | 0.019; 0.011 / 0.015 |

- The replicates come from the authors' `main_sim()` (code/authors_sim, commit f17300f), with borrowr 0.2.0 instead
  of 0.1.1.9999.
- Paper scenarios 1, 2, 3 are code scenarios 1, 3, 4. The authors' summary script says 1, 3, 5, but code scenario 5
  has 10 covariates; with code scenario 4 every Scenario 3 curve matches (pilot.json).
- The authors' parallel RNG streams cannot be recreated, so this is a new draw of the same experiment.

Rerun:
```bash
# on Cannon (R/4.5.1-fasrc01), once: Rscript install_b8.R   (or cannon_setup.sh for install + submission)
cd codebase/methods/B8_mem_bart/runs/2 && mkdir -p logs && sbatch fig1_cannon.slurm   # 33 tasks, ~9 min each
Rscript summarise_figure1.R 1000        # figure1_ours.csv / .pdf, actual.json
```
