# B12 runs/9: PIP operating characteristics on the binary OC grid (grid_v1)

Result: passed. NO_BORROW and FULL_POOL reproduce grid_v1 exactly in all 40 scenarios (difference 0), so the
replicates are the same as for the other nine methods, and PIP's rejection rate lies between the two in 40 of 40.

Finding: with the register defaults (alpha 0.05, psi_step 0.02) PIP hardly reacts to a historical shift. When the
historical controls are 0.10 worse, its type I error is 0.275 (30 controls) and 0.330 (60 controls), the highest on the
grid after full pooling. The prior weight of the informative component, 1 − ψ, stays at 0.93–1.00 even at a shift of
±0.20. The likely cause is the heavy tails that the Beta(1, 1) weak component gives the predictive mixture.

Setup: the 40 grid_v1 scenarios (`scripts/make_oc_grid.py`): p_control 0.30, three historical studies of 100 (one rate,
or ±0.05), shift −0.20 to +0.20, effect 0 or +0.15, 30 or 60 current controls, 1,000 replicates, same specs and seeds
as `examples/oc_full/grid_v1/`. PIP 1.1 gives the same 40 result files as 1.0 (grid_v1 has no conflict large enough
for the 1.0 error).

Type I error, homogeneous history:

| n_c | shift | NO_BORROW | FULL_POOL | PP 0.5 | NPP | SAM | RMAP | TTP | COMM | DISC | PIP | PIP mean 1 − ψ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | −0.20 | 0.028 | 0.918 | 0.796 | 0.196 | 0.072 | 0.111 | 0.159 | 0.095 | 0.140 | 0.253 | 0.94 |
| 30 | −0.10 | 0.019 | 0.349 | 0.255 | 0.126 | 0.095 | 0.078 | 0.208 | 0.062 | 0.223 | 0.275 | 0.99 |
| 30 | 0 | 0.019 | 0.026 | 0.019 | 0.012 | 0.027 | 0.011 | 0.032 | 0.013 | 0.031 | 0.025 | 1.00 |
| 30 | +0.10 | 0.029 | 0.002 | 0.002 | 0.003 | 0.027 | 0.010 | 0.040 | 0.018 | 0.026 | 0.005 | 0.99 |
| 30 | +0.20 | 0.019 | 0.000 | 0.000 | 0.000 | 0.018 | 0.005 | 0.035 | 0.008 | 0.019 | 0.010 | 0.95 |
| 60 | −0.20 | 0.016 | 0.976 | 0.878 | 0.123 | 0.030 | 0.069 | 0.049 | 0.068 | 0.039 | 0.114 | 0.93 |
| 60 | −0.10 | 0.024 | 0.445 | 0.301 | 0.142 | 0.128 | 0.082 | 0.271 | 0.077 | 0.236 | 0.330 | 0.98 |
| 60 | 0 | 0.028 | 0.023 | 0.019 | 0.016 | 0.029 | 0.018 | 0.027 | 0.015 | 0.029 | 0.024 | 1.00 |
| 60 | +0.10 | 0.025 | 0.001 | 0.001 | 0.001 | 0.020 | 0.006 | 0.030 | 0.009 | 0.022 | 0.001 | 0.98 |
| 60 | +0.20 | 0.025 | 0.000 | 0.000 | 0.001 | 0.024 | 0.011 | 0.034 | 0.018 | 0.025 | 0.020 | 0.93 |

Power at shift 0 (effect +0.15): PIP 0.615 with 30 controls (NO_BORROW 0.260, FULL_POOL 0.627) and 0.849 with 60
(0.509, 0.860). The heterogeneous history changes PIP by at most 0.04.

Rerun:
```
cd codebase/methods/B12_pip/runs/9
for s in specs/*.spec.json; do Rscript ../../../../../engines/exec/simulate.R --spec $s --out results/$(basename $s .spec.json).oc.json; done   # about 40 minutes on one core
python3 compare.py
```
