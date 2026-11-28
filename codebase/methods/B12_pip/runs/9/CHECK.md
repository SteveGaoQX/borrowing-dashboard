# B12 runs/9: PIP operating characteristics on the platform's binary OC grid

Status (2026-11-27, Sijia): **passed.** Same replicates as the nine methods of grid_v1 (both anchors reproduce it
exactly in all 40 scenarios), and PIP's rejection rate lies between no borrowing and full pooling in 40 of 40. One
finding to carry forward: with the register defaults (alpha 0.05) PIP hardly reacts to a historical shift at these
sample sizes, so its type I error under an unfavourable shift is the highest of the dynamic methods.

Re-run with PIP 1.1 (2026-11-27, after Steve's review of PR 3 fixed the binary p-value under large conflicts, runs/10):
all 40 result files are identical to the 1.0 run except run times and one control-rate bias that differs by 1e-16, and
actual.json and oc_comparison.csv are byte for byte the same. The conflicts on grid_v1 are not large enough to trigger
the 1.0 error, so the finding below is a property of PIP with alpha 0.05, not of that error.

## What is run

The 40 scenarios of grid_v1 (`scripts/make_oc_grid.py`, the legacy grid; Rockfish results in
`examples/oc_full/grid_v1/`): p_control 0.30, three historical studies of 100 (one rate, or spread ±0.05), historical
shift −0.20 … +0.20, effect 0 or +0.15, 30 or 60 current controls, 1,000 replicates, history redrawn in every
replicate. The same specs and seeds, run with three configurations: NO_BORROW, FULL_POOL and PIP (alpha 0.05,
psi_step 0.02, the register defaults), `engines/exec/simulate.R`, about one minute per scenario.

## Result (actual.json, oc_comparison.csv)

(a) Same data: NO_BORROW and FULL_POOL equal grid_v1 to the last digit (difference 0) in every scenario.
(b) PIP between the fences: 40 of 40.

Type I error (effect 0), homogeneous history; columns as in grid_v1:

| n_c | shift | NO_BORROW | FULL_POOL | PP 0.5 | NPP | SAM | RMAP | TTP | COMM | DISC | **PIP** | PIP mean 1 − ψ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | −0.20 | 0.028 | 0.918 | 0.796 | 0.196 | 0.072 | 0.111 | 0.159 | 0.095 | 0.140 | **0.253** | 0.94 |
| 30 | −0.10 | 0.019 | 0.349 | 0.255 | 0.126 | 0.095 | 0.078 | 0.208 | 0.062 | 0.223 | **0.275** | 0.99 |
| 30 | 0 | 0.019 | 0.026 | 0.019 | 0.012 | 0.027 | 0.011 | 0.032 | 0.013 | 0.031 | **0.025** | 1.00 |
| 30 | +0.10 | 0.029 | 0.002 | 0.002 | 0.003 | 0.027 | 0.010 | 0.040 | 0.018 | 0.026 | **0.005** | 0.99 |
| 30 | +0.20 | 0.019 | 0.000 | 0.000 | 0.000 | 0.018 | 0.005 | 0.035 | 0.008 | 0.019 | **0.010** | 0.95 |
| 60 | −0.20 | 0.016 | 0.976 | 0.878 | 0.123 | 0.030 | 0.069 | 0.049 | 0.068 | 0.039 | **0.114** | 0.93 |
| 60 | −0.10 | 0.024 | 0.445 | 0.301 | 0.142 | 0.128 | 0.082 | 0.271 | 0.077 | 0.236 | **0.330** | 0.98 |
| 60 | 0 | 0.028 | 0.023 | 0.019 | 0.016 | 0.029 | 0.018 | 0.027 | 0.015 | 0.029 | **0.024** | 1.00 |
| 60 | +0.10 | 0.025 | 0.001 | 0.001 | 0.001 | 0.020 | 0.006 | 0.030 | 0.009 | 0.022 | **0.001** | 0.98 |
| 60 | +0.20 | 0.025 | 0.000 | 0.000 | 0.001 | 0.024 | 0.011 | 0.034 | 0.018 | 0.025 | **0.020** | 0.93 |

Power at shift 0 (effect +0.15), homogeneous history: n_c 30, PIP 0.615 against NO_BORROW 0.260 and FULL_POOL 0.627;
n_c 60, 0.849 against 0.509 and 0.860. The heterogeneous history gives the same picture (PIP differs by at most 0.04).

Reading:

- **When the history agrees, PIP is almost full pooling**: power 0.615 / 0.849, the highest after FULL_POOL.
- **It barely detects a conflict**: the prior weight of the informative component, 1 − ψ, stays at 0.93–1.00 even
  at a shift of ±0.20. The conflict check (alpha 0.05, a prior-predictive p-value of 30 or 60 controls against
  300 historical ones) passes at a small ψ, because the weak component Beta(1, 1) gives the mixture predictive heavy
  tails. With a shift of −0.10 (historical controls worse), the type I error is 0.275 and 0.330, higher than every
  method on the grid except full pooling (next: the fixed power prior a0 = 0.5 at 0.255 / 0.301; of the dynamic
  methods, test-then-pool at 0.208 / 0.271).
  At −0.20 the type I error falls to 0.253 / 0.114, presumably because the posterior mixture then puts more weight on
  the weak component (not checked here).
- So with these defaults PIP behaves like a test of a large conflict only. A larger alpha (a stricter check) would
  make it react earlier: that is a calibration question for the platform's fair-start benchmark (Track S), not run
  here.

## Rerun

```
cd codebase/methods/B12_pip/runs/9
for s in specs/*.spec.json; do Rscript ../../../../../engines/exec/simulate.R --spec $s --out results/$(basename $s .spec.json).oc.json; done   # about 40 minutes on one core
python3 compare.py
```
Run in Claude's cloud workspace: R 4.3.3, RBesT 1.12.0, SAMprior 3.0.0 (PIP itself needs only base R).
