"""B2 runs/4: operating characteristics of PSCL against the known truth (examples/oc_demo_pscl, run 2026-10-17).

    cd codebase/methods/B2_pscl/runs/4 && python3 check.py        (reads oc_pscl_summary.csv, writes actual.json)

The replicates themselves are made by `scripts/run_oc_pscl.py 1000 11 8` (about 10 minutes on 8 cores; seeds and
settings in examples/oc_demo_pscl/*.spec.json); oc_pscl_summary.csv here is a copy of that run's summary.
Check (expected.json): in the scenarios where the covariates explain every difference between the sources (balanced,
imbalanced, poor_overlap), PSCL's control-rate bias and risk-difference bias against the true marginal values
(quadrature) are within 3 Monte Carlo SE at every total_borrow A. The drift scenarios are reported, not checked: an
outcome drift that no covariate explains is expected to pass into PSCL in proportion to A.
"""
import csv, json, math
rows = list(csv.DictReader(open("oc_pscl_summary.csv")))
no_drift = {"balanced", "imbalanced", "poor_overlap"}
cells, ok = [], True
for r in rows:
    if r["method"] != "PSCL":
        continue
    n = int(r["reps"]) - int(r["failed"])
    # Monte Carlo SE of the bias = SD / sqrt(n); the summary has no pc_sd, so SD comes from RMSE^2 = bias^2 + SD^2 (n - 1) / n
    sd_pc = math.sqrt(max(float(r["pc_rmse"]) ** 2 - float(r["pc_bias"]) ** 2, 0.0) * n / (n - 1))
    z_pc = float(r["pc_bias"]) / (sd_pc / math.sqrt(n))
    z_rd = float(r["rd_bias"]) / (float(r["rd_sd"]) / math.sqrt(n))
    checked = r["scenario"] in no_drift
    passed = (abs(z_pc) <= 3 and abs(z_rd) <= 3) if checked else None
    ok = ok and (passed is not False)
    cells.append({"cell": r["cell"], "scenario": r["scenario"], "total_borrow": float(r["total_borrow"]), "replicates": n,
                  "pc_bias": float(r["pc_bias"]), "z_pc_bias": z_pc, "rd_bias": float(r["rd_bias"]), "z_rd_bias": z_rd,
                  "rd_coverage": float(r["rd_coverage"]), "rejection_rate": float(r["rejection_rate"]),
                  "checked": checked, "pass": passed})
chk = [c for c in cells if c["checked"]]
out = {"source": "examples/oc_demo_pscl/oc_pscl_summary.csv (run 2026-10-17, 1000 replicates per cell)",
       "checked_cells": len(chk), "max_abs_z_pc_bias": max(abs(c["z_pc_bias"]) for c in chk),
       "max_abs_z_rd_bias": max(abs(c["z_rd_bias"]) for c in chk), "pass": ok, "cells": cells}
json.dump(out, open("actual.json", "w"), indent=1)
print(f"{len(chk)} checked cells: max |z| control-rate bias {out['max_abs_z_pc_bias']:.2f}, risk-difference bias "
      f"{out['max_abs_z_rd_bias']:.2f} -> {'PASS' if ok else 'FAIL'}")
raise SystemExit(0 if ok else 1)
