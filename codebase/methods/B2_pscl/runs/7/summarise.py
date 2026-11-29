"""B2 runs/7: summarise the supplementary PSCL OC study (results/*.oc.json) and run the checks; writes actual.json and
oc_summary.csv.     cd codebase/methods/B2_pscl/runs/7 && python3 summarise.py

Check (expected.json), the pass / fail of this run:
  (a) check_imbalanced_null reproduces examples/oc_demo_pscl/imbalanced_null.oc.json (same seed, run 2026-10-17 on
      R 4.5.1): rejection rates and coverages equal, every other summary within 1e-6 (psrwe's overlap coefficients come
      from R's integrate(), whose last digits differ between R versions; NO_BORROW, FULL_POOL and A = 0 do not use
      them and agree exactly); and every cell ran.
Reported, not pass / fail (the purpose of the study is to find where PSCL breaks):
  (b) bias flags: in cells where no outcome drift is simulated and all four covariates enter the PS model, PSCL's
      control-rate (mean) bias and risk-difference (mean-difference) bias in Monte Carlo SE units; |z| > 3 is flagged.
"""
import csv, glob, json, math, os
here = os.path.dirname(os.path.abspath(__file__))
orig = os.path.join(here, "..", "..", "..", "..", "..", "examples", "oc_demo_pscl", "imbalanced_null.oc.json")
rows, cells = [], []
ok_check = None
for f in sorted(glob.glob(os.path.join(here, "results", "*.oc.json"))):
    d = json.load(open(f)); spec = d["cell"]; cid = spec["cell_id"]
    if cid.startswith("check_"):
        o = {r["config_id"]: r for r in json.load(open(orig))["results"]}
        exact, other = [], []
        for r in d["results"]:
            for blk in ("rd", "p_control"):
                for k, v in r[blk].items():
                    (exact if k in ("rejection_rate", "coverage", "fitted") else other).append(abs(v - o[r["config_id"]][blk][k]))
        ok_check = max(exact) == 0 and max(other) <= 1e-6
        cells.append({"cell": cid, "rejection_coverage_max_abs_diff": max(exact), "other_max_abs_diff": max(other), "pass": ok_check}); continue
    sp = spec["scenario_parameters"]
    explained = sp["outcome_drift"] == 0 and spec["group"] != "ps_misspecified"
    for r in d["results"]:
        if r["method_id"] != "PSCL" and spec.get("outcome", "binary") != "binary":
            continue
        n = r["rd"]["fitted"]
        z_rd = r["rd"]["bias"] / (r["rd"]["sd_estimate"] / math.sqrt(n))
        z_pc = r["p_control"]["bias"] / (r["p_control"]["sd_estimate"] / math.sqrt(n))
        checked = explained and r["method_id"] == "PSCL"
        passed = (abs(z_rd) <= 3 and abs(z_pc) <= 3) if checked else None
        row = {"cell": cid, "group": spec["group"], "outcome": spec.get("outcome", "binary"), "gamma": spec["gamma"],
               "n_control": sp["n_control"], "n_strata": spec["n_strata"], "allocation": spec["allocation"],
               "ps_covariates": "+".join(spec.get("ps_covariates", ["x1", "x2", "x3", "x4"])),
               "ext_shift": sp["ext_shift"], "ext_scale": sp["ext_scale"], "outcome_drift": sp["outcome_drift"],
               "config": r["config_id"], "rejection_rate": r["rd"]["rejection_rate"], "rejection_mc_se": r["rd"]["rejection_mc_se"],
               "rd_bias": r["rd"]["bias"], "z_rd_bias": z_rd, "rd_coverage": r["rd"]["coverage"], "rd_rmse": r["rd"]["rmse"],
               "pc_bias": r["p_control"]["bias"], "z_pc_bias": z_pc, "se_over_sd": (r.get("mean_se_rd") or float("nan")) / r["rd"]["sd_estimate"],
               "mean_borrowed": r.get("mean_borrowed"), "trimmed_frac": r.get("mean_trimmed_frac"), "fitted": n, "failed": r.get("failed"),
               "bias_checked": checked, "within_3_mc_se": passed}
        rows.append(row)
with open(os.path.join(here, "oc_summary.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
chk = [r for r in rows if r["bias_checked"]]
import glob as _g
n_cells = len(open(os.path.join(here, "cells", "index.txt")).read().split()) if os.path.exists(os.path.join(here, "cells", "index.txt")) else None
ran = len(_g.glob(os.path.join(here, "results", "*.oc.json")))
out = {"cells_run": ran, "check_reproduces_original": ok_check, "bias_checked_rows": len(chk),
       "bias_flagged_rows": [(r["cell"], r["config"], round(r["z_rd_bias"], 2), round(r["z_pc_bias"], 2)) for r in chk if not r["within_3_mc_se"]],
       "pass": bool(ok_check) and ran == 41, "check_cell": cells, "rows": rows}
out["inverse_distance_nan_se"] = {os.path.basename(f).replace(".invdist_nan.json", ""): json.load(open(f))["by_total_borrow"]
                                  for f in sorted(glob.glob(os.path.join(here, "results", "*.invdist_nan.json")))}
json.dump(out, open(os.path.join(here, "actual.json"), "w"), indent=1)
print(f"{ran} cells run; original reproduced: {ok_check}; bias flags {len(out['bias_flagged_rows'])} of {len(chk)} -> {'PASS' if out['pass'] else 'FAIL'}")
for f in out["bias_flagged_rows"]: print("  flag", f)
raise SystemExit(0 if out["pass"] else 1)
