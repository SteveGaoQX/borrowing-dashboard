# B2 runs/4: operating characteristics against the known truth (binary)

Result: passed. In the 24 cells without unmeasured drift, the control-rate and risk-difference biases are within 3
Monte Carlo SE (largest |z| 1.73 and 1.79). The 16 drift cells are reported, not checked (expected.json).

Data: the OC study of 2026-10-17 (`examples/oc_demo_pscl/`): 100 treated + 50 controls, 300 external controls, four
covariates, logistic outcome; 5 scenarios × null / alternative × A ∈ {0, 25, 50, 100}; 1,000 replicates; 5 strata,
distance allocation, jackknife SE, Wald interval. Truth by quadrature. `check.py` reads the copied summary.

- No drift (balanced, imbalanced, poor_overlap): RD coverage 0.92–0.95. The Wald interval is a little
  anti-conservative with about 10 controls per stratum: type I error 0.035–0.043 at A = 0, 0.025–0.037 at A = 100,
  against the one-sided 0.025.
- +0.6 logit drift that no covariate explains: control-rate bias +0.041, +0.062, +0.083 with A (alternative), type I
  error 0, power 0.49 → 0.20.
- −0.6 logit drift: control-rate bias −0.037 to −0.073, type I error 0.096, 0.151, 0.252 at A = 25, 50, 100.

The drift results are a property of the method: total_borrow is fixed in advance and does not react to conflict.

Rerun:
```
.venv/bin/python scripts/run_oc_pscl.py 1000 11 8           # the replicates, about 10 minutes on 8 cores
cd codebase/methods/B2_pscl/runs/4 && python3 check.py
```
