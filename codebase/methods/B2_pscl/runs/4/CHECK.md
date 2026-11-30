# B2 runs/4: operating characteristics against the known truth (binary)

Status (2026-11-26, Sijia): **passed** in the 24 cells where the covariates explain every difference between the
sources: control-rate and risk-difference bias within 3 Monte Carlo SE (largest |z| 1.73 and 1.79). The two drift
scenarios behave as expected for a method that cannot see unmeasured drift (below).

## What is checked

The OC study of 2026-10-17 (`examples/oc_demo_pscl/`, FINDINGS.md there): current trial 100 treated + 50 controls,
300 external controls, four covariates, logistic outcome, generator `dynborrow.sim.participants`; 5 scenarios ×
null / alternative × total_borrow A ∈ {0, 25, 50, 100}; 1,000 replicates per cell; PSCL with 5 strata, distance
allocation, jackknife SE, Wald interval. The truth (marginal rates over the current-trial covariate distribution) is
computed by quadrature in each cell's spec file. `oc_pscl_summary.csv` is a copy of that run's summary; `check.py`
computes the bias z-scores and writes actual.json.

## Result (actual.json)

- balanced, imbalanced, poor_overlap (24 cells): every control-rate and risk-difference bias within 3 MC SE.
  RD coverage 0.92–0.95; the Wald interval is slightly anti-conservative with about 10 current controls per stratum
  (type I error against the nominal one-sided 0.025: 0.035–0.043 at A = 0, 0.025–0.037 at A = 100), see FINDINGS.md finding 4.
- imbalanced_drift (+0.6 logit drift that no covariate explains): control-rate bias grows with A (+0.041, +0.062,
  +0.083 under the alternative), type I error falls to 0, power from 0.49 to 0.20.
- imbalanced_drift_neg (−0.6 logit drift): control-rate bias −0.037 to −0.073, type I error 0.096, 0.151, 0.252 at
  A = 25, 50, 100.

These are properties of the method (total_borrow is fixed in advance and does not react to conflict), not of the code.

## Rerun

```
# the replicates (about 10 minutes on 8 cores): .venv/bin/python scripts/run_oc_pscl.py 1000 11 8
cd codebase/methods/B2_pscl/runs/4 && python3 check.py   # from the copied summary
```
