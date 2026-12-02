"""B6 runs/5: compare actual_raw.json (run.R) with the vignette's printed numbers (expected.json); writes actual.json."""
import json, math, sys
exp = json.load(open("expected.json")); raw = json.load(open("actual_raw.json"))
key = {"mean": "mean", "median": "median", "sd": "sd", "mad": "mad", "q5": "5%", "q95": "95%", "ess_bulk": "ess_bulk",
       "q2.5": "2.5%", "q97.5": "97.5%"}
def half_unit(x):
    """Half a unit in the last printed digit, from the 3 significant digits the tibble prints (ESS: integer)."""
    if float(x).is_integer() and abs(x) > 100: return 0.5
    e = math.floor(math.log10(abs(x))) - 2
    return 0.5 * 10 ** e
out = {"versions": raw["versions"], "cells": [], "divergent": {}}
fails = 0
for model in ("exponential", "weibull_ph"):
    rows = {r["variable"]: r for r in raw[model]["summary"]}
    out["divergent"][model] = raw[model]["divergent"]
    for var, stats in exp[model].items():
        for st, v in stats.items():
            a = rows[var][key[st]]
            tol = half_unit(v) + 1e-12
            ok = abs(a - v) <= tol
            fails += not ok
            out["cells"].append({"model": model, "variable": var, "stat": st, "vignette": v, "ours": a,
                                 "abs_diff": abs(a - v), "tolerance": tol, "pass": ok})
out["n_cells"] = len(out["cells"]); out["n_fail"] = fails
out["n_checks"] = out["n_cells"]; out["n_passed"] = out["n_cells"] - fails
out["verdict"] = "passed" if not fails else ("partly passed" if fails < out["n_cells"] else "not passed"); out["pass"] = not fails
json.dump(out, open("actual.json", "w"), indent=1)
print(f"{out['n_cells']} printed numbers compared, {fails} outside half a unit of the last printed digit")
for c in out["cells"]:
    if not c["pass"]: print("  FAIL", c)
sys.exit(1 if fails else 0)
