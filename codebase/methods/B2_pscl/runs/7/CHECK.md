# B2 runs/7: supplementary PSCL operating characteristics (sample size, strata, allocation, PS model, continuous overlap)

Verdict (actual.json `pass`): **passed, 2 of 2 criteria of expected.json:** the repeated original cell reproduces `examples/oc_demo_pscl/imbalanced_null.oc.json` (rejection rates and coverages equal), and all 41 cells ran. The bias flags and the other findings below are reported, not pass / fail criteria. 40 new cells × 1,000 replicates, plus one cell that repeats the original study
exactly. This study fills the two gaps listed in the B2 to-dos: the original study (`examples/oc_demo_pscl`, runs/4)
had one design point, and the continuous study had no poor-overlap scenario. It found two problems, both described
below: psrwe's inverse_distance allocation gives undefined SEs when overlap is poor, and 10 strata with 50 current
controls make the Wald interval anti-conservative.

## What is run

The original study's design (`scripts/run_oc_pscl.py`, `engines/exec/simulate_pscl.R`): 100 treated and 50 current
controls, 300 external controls, four covariates, logistic outcome, PSCL with 5 PS strata, distance allocation,
jackknife SE, Wald interval, total_borrow A ∈ {0, 25, 50, 100}, NO_BORROW and FULL_POOL as anchors. One thing is changed
per group:

| group | what changes | scenarios |
|---|---|---|
| sample size | 25 or 100 current controls (treated twice that) | balanced, imbalanced, imbalanced_drift_neg |
| strata | 3 or 10 PS strata | the same three |
| allocation | inverse_distance | balanced, imbalanced, poor_overlap, imbalanced_drift_neg |
| PS model wrong | x3, x4 left out of the PS model (imbalanced); or external SDs × 0.6, so the true log-PS is quadratic, fitted with main effects | — |
| continuous | identity-link outcome (effect 3, residual SD 6), poor overlap and, as a reference, imbalanced | PSCL only |

Each with no effect (type I error) and with the effect (power). `gen.py` draws the replicates with the platform's
generator `dynborrow.sim.participants`; `run_cell.R` is `engines/exec/simulate_pscl.R` with three generalisations (PS
covariates from the spec, continuous outcome, anchors only for binary). `summarise.py` writes `oc_summary.csv` and
`actual.json`.

## Check: the runner reproduces the original study

`check_imbalanced_null` repeats the original cell `imbalanced_null` with its seed. Rejection rates and coverages are
identical for all six configurations; the other summaries agree within 1e-6, and exactly where no overlap
coefficient is involved (A = 0, the anchors). The overlaps come from R's `integrate()`, which differs in the last
digits between R 4.5.1 (original) and 4.3.3 (here). All 41 cells ran; PSCL failed in 3 + 2 of 1,000 replicates of the
continuous poor-overlap cells (psrwe's overlap integration: "roundoff error").

## Results (oc_summary.csv): type I error for A = 0 / 25 / 50 / 100, NO_BORROW, FULL_POOL

| cell | PSCL A = 0 | 25 | 50 | 100 | NO_BORROW | FULL_POOL |
|---|---|---|---|---|---|---|
| 25 controls, balanced | **0.056** | 0.025 | 0.024 | 0.025 | 0.031 | 0.021 |
| 25 controls, imbalanced | **0.053** | 0.034 | 0.027 | 0.025 | 0.028 | 0.009 |
| 25 controls, drift −0.6 | 0.051 | **0.110** | **0.169** | **0.232** | 0.023 | 0.194 |
| 100 controls, balanced | 0.031 | 0.028 | 0.026 | 0.027 | 0.025 | 0.028 |
| 100 controls, imbalanced | 0.029 | 0.027 | 0.021 | 0.019 | 0.025 | 0.004 |
| 100 controls, drift −0.6 | 0.027 | 0.059 | **0.130** | **0.238** | 0.024 | 0.303 |
| 3 strata, balanced | 0.038 | 0.029 | 0.029 | 0.030 | 0.027 | 0.024 |
| 3 strata, imbalanced | 0.030 | 0.029 | 0.024 | 0.024 | 0.024 | 0.002 |
| 10 strata, balanced | **0.058** | 0.040 | 0.039 | 0.041 | 0.037 | 0.028 |
| 10 strata, imbalanced | **0.057** | 0.030 | 0.032 | 0.029 | 0.025 | 0.006 |
| inverse_distance, balanced | 0.041 | 0.036 | 0.038 | 0.036 | 0.027 | 0.032 |
| PS without x3, x4, imbalanced | 0.036 | 0.024 | 0.014 | 0.013 | 0.020 | 0.003 |
| PS main effects, true quadratic | 0.038 | 0.037 | 0.033 | 0.031 | 0.022 | 0.005 |
| continuous, poor overlap | 0.036 | 0.024 | 0.024 | 0.023 | — | — |
| continuous, imbalanced | 0.025 | 0.020 | 0.025 | 0.018 | — | — |

Monte Carlo SE about 0.005 at 0.025.

Reading:

1. **Sample size.** With 25 current controls the Wald interval at A = 0 is too narrow (SE / SD 0.88–0.92, coverage
   0.91–0.92, type I error 0.051–0.056); borrowing repairs it (0.024–0.034 at A ≥ 25). With 100 controls everything is
   near nominal (type I error 0.019–0.031, coverage 0.94–0.95). Power at A = 100: 0.51 / 0.48 with 25 controls (balanced
   / imbalanced) and 0.94 / 0.89 with 100. The unmeasured drift passes into PSCL at every sample size (type I error
   0.23–0.24 at A = 100). With 25 controls (50 treated), 3–15 of 1,000 replicates have a stratum without a treated
   patient, where psrwe returns no estimate; the rates above are over the others.
2. **Strata.** 10 strata leave 5 current controls per stratum: at A = 0 the type I error is 0.057–0.058 and the
   coverage 0.90 (SE / SD 0.87), and at A = 100 still 0.029–0.041 with coverage 0.92–0.94. 3 strata keep the interval
   honest (type I error 0.024–0.038), but remove less of the imbalance: the control-rate bias at A = 100 under
   imbalance is +0.0043 / +0.0044 without / with the effect (3.7–4.0 Monte Carlo SE, flagged), against +0.0007 to
   +0.0012 with 5 (runs/4) or 10 strata. Small, but it grows
   with A. With 10 strata, 18–35 of 1,000 replicates have a stratum without a treated
   patient (no estimate). Five strata, the default, are the best of the three here.
3. **inverse_distance allocation: undefined SEs (psrwe).** A stratum with fewer than 10 external controls gets overlap
   0; distance allocation then gives it no borrowing, but inverse_distance still gives it the share 1/(1 − 0). With one
   external control in that stratum, N_borrow = 1 and the jackknife that leaves it out has no external data, so the SE
   is NaN. Replicates with an undefined SE (`invdist_nan.R`, the same for A = 25, 50, 100): balanced 0, imbalanced
   2–5, drift 1–3, **poor overlap 348–367 of 1,000**. The simulator then reports no rejection rate for those cells.
   Over the finite replicates, inverse_distance behaves like distance (imbalanced type I error 0.031–0.033, power
   0.62–0.74; poor overlap 0.025–0.027), but it borrows less under poor overlap (33 of 100 against 84). If the platform
   ever offers inverse_distance, the engine has to handle these strata.
4. **PS model wrong.** Leaving the two binary confounders out of the PS model leaves a control-rate bias of +0.013 / +0.014
   (without / with the effect) at A = 100 (the external controls look better), so the type I error falls to 0.013 and the power gain shrinks (0.66 vs
   0.72 with the full model). A quadratic true log-PS fitted with main effects does no harm here (bias −0.001,
   type I error 0.031–0.038): stratifying on the PS is robust to that.
5. **Continuous, poor overlap.** 54–55 % of the external controls are trimmed and borrowing reaches 83–84 of 100. Type
   I error 0.023–0.036 and coverage 0.94–0.95 are fine, but under the effect the control-mean bias at A = 100 is +0.09
   (3.0 Monte Carlo SE, flagged; 0.013 of the current-control outcome SD 7.1), and the power gain is small (0.68 → 0.71), as in the binary
   poor-overlap scenario.

The five flagged rows (3 strata × imbalanced at A = 50, 100; continuous poor overlap at A = 100) are reported as
findings: none of them is a code error, they are residual confounding of a coarse stratification or of a poorly
overlapping PS.

## Rerun

```
cd codebase/methods/B2_pscl/runs/7
PYTHONPATH=../../../../../src python3 gen.py 1000              # cells/ (about 1.1 GB, a few minutes)
for c in $(cat cells/index.txt); do Rscript run_cell.R --spec cells/$c.spec.json --reps cells/$c.reps.csv --out results/$c.oc.json; done   # about 3 min per cell
for c in $(ls cells/invdist_*.spec.json | xargs -n1 basename | sed 's/.spec.json//'); do Rscript invdist_nan.R $c; done
python3 summarise.py
```
Run in Claude's cloud workspace, R 4.3.3, psrwe 3.2.2, two cores, about 70 minutes.
