# B1 runs/4: Wang et al. (2019) Tables 1–2 with psrwe, 16 configurations × 3,000 data sets

Result: partly reproduced, 293 of 400 checks (bias, MSE, interval width and coverage of all 96 rows, plus 16 checks
of the fast route against psrwe's Stan fit).

| | continuous | binary |
|---|---|---|
| Scenario II (external a mixture) | 90 / 96 | 96 / 96 |
| Scenario I (external mean 1.2, variance 1.5) | 36 / 96 | 55 / 96 |

Scenario II is reproduced. The only misses are the MSE of the six rows with p = 15, N1 = 200, which are lower than the
paper's by 1.2–2.0 (×100, 8–10 %).

Scenario I is not. Our data agree with the paper's: the external patients left after trimming match Table 1's N0
(2890 against 2893, 2870 against 2874, …). But:
- no stratification, continuous: the bias is 1.5–1.8 times the paper's (7.2 against 4.4 × 100 at p = 10, N1 = 200,
  A = 20); binary 1.1–1.25 times, mostly within the limit;
- both stratified strategies: bias and MSE mostly agree, but the 95 % intervals are narrower (continuous 0.70 against
  0.87, binary 0.108 against 0.12 at the same setting) and cover less (0.84 against 0.93, 0.91 against 0.93).

The paper does not state the PS model of its simulations. With squared terms of the continuous covariates added to the
PS (`ps_squares.R`, fixed proportion, 500 data sets per configuration), the coverage of all 16 Scenario I rows agrees
with the paper (0.91–0.95 against 0.91–0.93) and the widths come close (0.87 against 0.87, 1.29 against 1.26; 9 of 16
within the limit). The no-stratification bias moves towards the paper's (5.9 against 4.4), but fewer external patients
are kept (2792 against 2893). So no setting we tried reproduces every Scenario I number. The comparison is in
actual.json (`ps_with_squares_scenario_I`, each value as [squares, linear, paper]).

In the paper's tables but not its text: the stratified intervals are too narrow even where the bias is small (Scenario
II coverage 0.66–0.88 in our run, 0.67–0.88 in the paper).

How: data from Section 3.1 (`dgp.R`; binary intercept from `truth.R`), psrwe 3.2-2, logistic PS with all covariates in
linear terms, trimming, 5 strata by the current patients. Fully Bayesian = psrwe `prior_type = "random"` with Stan
(1 chain × 2000). No stratification and fixed proportion use their closed-form posteriors. `check_fast.R` shows these
equal psrwe_powerp on full-size data sets: means within 1.9 Monte Carlo SEs, interval ends within 0.07 posterior SD.

Pass rule (expected.json): |ours − paper| ≤ 0.005 (rounding) + 3 √(1/10000 + 1/3000) × SD of the quantity, using
√(c (1 − c)) at the paper's c for coverage.

Files: `replicates.csv.gz` (every data set: posterior mean and 95 % interval per strategy and A), `summary.csv` (one line
per table row), `ps_squares.csv.gz`, `check_fast.csv`, `actual.json` (all 400 checks).

Rerun on Cannon: `bash setup_cannon.sh` from this folder (installs beastt, then `sbatch run_cannon.slurm`, which also
runs runs/1–3; about 1 h on 32 cores), then `python3 summarise.py`.
