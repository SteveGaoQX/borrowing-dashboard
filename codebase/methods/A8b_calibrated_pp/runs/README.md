# A8b — CPP evidence

The implementation and saved evidence cover Pan et al. (2017), Table 2 (normal) and Table 3 (binary). Results are consolidated tables, not one folder per fit. Scientific scope and unresolved differences are described in [../README.md](../README.md).

| Evidence | Files | Outcome |
|---|---|---|
| Posterior, KS, calibration and sequential checks | `../code/cppborrowpaper/tests/` | Numerical checks pass; printed and model-derived normal expressions remain distinct. |
| Table 2 | `normal_results.csv`, `normal_calibration.csv`, `calibration_history.csv` | 50 scenarios, 10,000 trials each; mean/max probability difference 4.2202/8.37 percentage points. |
| Table 3, literal mapping | `binary_literal.csv` | All ten calibrations give negative b; no valid full-table outcome. |
| Exploratory binary Plan B | `plan_b_results.csv`, `plan_b_calibration.csv` | 40/50 cells computed; mean/max probability difference 1.189/2.89 points. Not author-confirmed. |
| Literal normal posterior audit | `printed_*.csv` | First-look invalid-df evidence; blocked cells remain NA, not zero. |
| Execution and replay checks | `validation.json` | Records full replay, independent numerical checks and environment. |

From the repository root, audit without simulation:

```sh
python3 codebase/methods/A8b_calibrated_pp/verify.py
Rscript codebase/methods/A8b_calibrated_pp/runs/run.R check
```

Full modes use `derived`, `printed` or `plan-b`, followed by a new empty output directory. The paper values are stored once in `../code/cppborrowpaper/inst/extdata/paper_targets.csv`. No raw trial output, logs, caches, installed libraries or source tarball is included. A8 cross-implementation checks and platform adoption remain pending.
