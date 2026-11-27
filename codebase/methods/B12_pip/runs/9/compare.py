"""B12 runs/9: PIP operating characteristics on the platform's binary OC grid (grid_v1), the same replicates as the
nine methods already there.

    cd codebase/methods/B12_pip/runs/9 && python3 compare.py      (reads results/*.oc.json and examples/oc_full/grid_v1)

The replicates: `specs/` holds the 40 grid_v1 scenario specs (examples/oc_full/specs, the same seeds) with three
configurations, NO_BORROW, FULL_POOL and PIP (alpha 0.05, psi_step 0.02, the register defaults); each was run with
`Rscript engines/exec/simulate.R --spec specs/<s>.spec.json --out results/<s>.oc.json` (1000 replicates, about 1 minute
per scenario on one core).
Checks:
  (a) same data: NO_BORROW and FULL_POOL reproduce grid_v1 exactly in every scenario (bias, RMSE, coverage, rejection);
  (b) PIP's rejection rate lies between NO_BORROW's and FULL_POOL's within 2 Monte Carlo SE in every scenario
      (psi = 0 is full pooling and psi = 1 is no borrowing, and psi is chosen from the current controls).
Writes actual.json (every scenario, PIP next to all ten methods) and oc_comparison.csv.
"""
import csv, glob, json, math, os
here = os.path.dirname(os.path.abspath(__file__))
grid = os.path.join(here, "..", "..", "..", "..", "..", "examples", "oc_full", "grid_v1")
keys = ["bias_rd", "rmse_rd", "coverage_rd", "rejection_rate"]
rows, cells, ok_same, ok_between = [], [], True, True
for f in sorted(glob.glob(os.path.join(here, "results", "*.oc.json"))):
    ours = json.load(open(f)); sid = ours["scenario"]["scenario_id"]
    ref = json.load(open(os.path.join(grid, sid + ".oc.json")))
    o = {r["config_id"]: r for r in ours["results"]}; g = {r["config_id"]: r for r in ref["results"]}
    same = max(abs(o[c][k] - g[c][k]) for c in ("no_borrow", "full_pool") for k in keys)
    ok_same &= same <= 1e-12
    p, nb, fp = o["pip_a0.05"], o["no_borrow"], o["full_pool"]
    se = math.sqrt(p["rejection_mc_se"] ** 2 + max(nb["rejection_mc_se"], fp["rejection_mc_se"]) ** 2)
    lo, hi = min(nb["rejection_rate"], fp["rejection_rate"]), max(nb["rejection_rate"], fp["rejection_rate"])
    between = lo - 2 * se <= p["rejection_rate"] <= hi + 2 * se
    ok_between &= between
    sc = ours["scenario"]
    cell = {"scenario": sid, "n_control": sc["n_control"], "effect": round(sc["p_treatment"] - sc["p_control"], 4),
            "history_rates": [h["p"] for h in sc["historical"]], "anchors_max_abs_diff_vs_grid_v1": same,
            "pip": {k: p[k] for k in keys + ["rejection_mc_se", "mean_weight", "failed"]}, "pip_between_fences": between,
            "rejection_rate_by_method": {**{c: g[c]["rejection_rate"] for c in g}, "pip_a0.05": p["rejection_rate"]},
            "rmse_rd_by_method": {**{c: g[c]["rmse_rd"] for c in g}, "pip_a0.05": p["rmse_rd"]}}
    cells.append(cell)
    for c, r in list(g.items()) + [("pip_a0.05", p)]:
        rows.append({"scenario": sid, "config_id": c, **{k: r[k] for k in keys}, "mean_weight": r.get("mean_weight")})
with open(os.path.join(here, "oc_comparison.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["scenario", "config_id"] + keys + ["mean_weight"]); w.writeheader(); w.writerows(rows)
out = {"scenarios": len(cells), "same_data_as_grid_v1": ok_same, "pip_between_fences_all": ok_between,
       "pip_between_fences_count": sum(c["pip_between_fences"] for c in cells), "pass": ok_same and ok_between, "cells": cells}
json.dump(out, open(os.path.join(here, "actual.json"), "w"), indent=1)
print(f"{len(cells)} scenarios; anchors identical to grid_v1: {ok_same}; PIP between the fences in "
      f"{out['pip_between_fences_count']}/{len(cells)} -> {'PASS' if out['pass'] else 'FAIL'}")
raise SystemExit(0 if out["pass"] else 1)
