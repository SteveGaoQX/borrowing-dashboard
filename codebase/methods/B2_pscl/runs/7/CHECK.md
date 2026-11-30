# B2 runs/7: supplementary PSCL operating characteristics

Result: passed, both criteria of expected.json. The repeated original cell reproduces
`examples/oc_demo_pscl/imbalanced_null.oc.json` (rejection rates and coverages identical, other summaries within 1e-6),
and all 41 cells ran.

Findings (reported, not criteria):
1. 25 current controls: at A = 0 the Wald interval is too narrow (type I error 0.051–0.056, coverage 0.91–0.92);
   borrowing brings it back to 0.024–0.034. 100 controls: near nominal everywhere.
2. 10 strata (5 controls each): type I error 0.057–0.058 at A = 0. 3 strata keep the interval honest but leave more
   imbalance: control-rate bias +0.0043 at A = 100 (3.7–4.0 MC SE). 5 strata, the default, is the best of the three.
3. inverse_distance: psrwe gives a NaN SE when a stratum with overlap 0 still gets borrowing and has one external
   control. Under poor overlap 348–367 of 1,000 replicates have no SE. The engine would have to handle this before
   inverse_distance is offered.
4. PS model missing x3 and x4: control-rate bias +0.013 at A = 100, type I error down to 0.013. A quadratic true log-PS
   fitted with main effects does no harm.
5. Continuous, poor overlap: 54–55 % trimmed; type I error 0.023–0.036 is fine, control-mean bias +0.09 at A = 100
   (3.0 MC SE), power 0.68 → 0.71.
6. Unmeasured drift −0.6 passes into PSCL at every sample size (type I error 0.23–0.24 at A = 100).

The five rows with |bias| > 3 MC SE (3 strata × imbalanced at A = 50, 100; continuous poor overlap at A = 100) are
residual confounding from coarse strata or poor overlap, not code errors.

Design: as the original study (100 treated, 50 controls, 300 external, four covariates, 5 strata, distance, jackknife,
Wald, A ∈ {0, 25, 50, 100}, NO_BORROW and FULL_POOL as anchors), changing one thing per group: 25 or 100 controls; 3 or
10 strata; inverse_distance; PS model wrong; continuous outcome with poor overlap. Each without and with the effect,
1,000 replicates. PSCL failed in 3 + 2 of 1,000 replicates of the continuous poor-overlap cells (psrwe's overlap
integration).

Type I error (MC SE about 0.005):

| cell | PSCL A = 0 | 25 | 50 | 100 | NO_BORROW | FULL_POOL |
|---|---|---|---|---|---|---|
| 25 controls, balanced | 0.056 | 0.025 | 0.024 | 0.025 | 0.031 | 0.021 |
| 25 controls, imbalanced | 0.053 | 0.034 | 0.027 | 0.025 | 0.028 | 0.009 |
| 25 controls, drift −0.6 | 0.051 | 0.110 | 0.169 | 0.232 | 0.023 | 0.194 |
| 100 controls, balanced | 0.031 | 0.028 | 0.026 | 0.027 | 0.025 | 0.028 |
| 100 controls, imbalanced | 0.029 | 0.027 | 0.021 | 0.019 | 0.025 | 0.004 |
| 100 controls, drift −0.6 | 0.027 | 0.059 | 0.130 | 0.238 | 0.024 | 0.303 |
| 3 strata, balanced | 0.038 | 0.029 | 0.029 | 0.030 | 0.027 | 0.024 |
| 3 strata, imbalanced | 0.030 | 0.029 | 0.024 | 0.024 | 0.024 | 0.002 |
| 10 strata, balanced | 0.058 | 0.040 | 0.039 | 0.041 | 0.037 | 0.028 |
| 10 strata, imbalanced | 0.057 | 0.030 | 0.032 | 0.029 | 0.025 | 0.006 |
| inverse_distance, balanced | 0.041 | 0.036 | 0.038 | 0.036 | 0.027 | 0.032 |
| PS without x3, x4, imbalanced | 0.036 | 0.024 | 0.014 | 0.013 | 0.020 | 0.003 |
| PS main effects, true quadratic | 0.038 | 0.037 | 0.033 | 0.031 | 0.022 | 0.005 |
| continuous, poor overlap | 0.036 | 0.024 | 0.024 | 0.023 | — | — |
| continuous, imbalanced | 0.025 | 0.020 | 0.025 | 0.018 | — | — |


Rerun:
```
cd codebase/methods/B2_pscl/runs/7
PYTHONPATH=../../../../../src python3 gen.py 1000              # cells/ (about 1.1 GB)
for c in $(cat cells/index.txt); do Rscript run_cell.R --spec cells/$c.spec.json --reps cells/$c.reps.csv --out results/$c.oc.json; done   # about 3 min per cell
for c in $(ls cells/invdist_*.spec.json | xargs -n1 basename | sed 's/.spec.json//'); do Rscript invdist_nan.R $c; done
python3 summarise.py
```
