"""B12: WOW's PIP (Monte Carlo rule in PIP_functions.R, as run on MDS-1 by the WAIC_gated project) vs the exact MDS-1
reference answers (code/mds1_reference/M4_PIP.csv), matched on replicate and setting. In the WOW output w_PIP is the
weight of the informative component, so the WOW psi (weight of the vague component) is 1 - w_PIP.
Run: python3 codebase/methods/B12_pip/compare_wow_vs_mds1_reference.py   ->  compare_wow_vs_mds1_reference.json"""
import csv, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
WOW = HERE.parents[1] / "own_projects" / "WAIC_gated" / "evidence" / "mds1_validation" / "waic_gated_on_mds1.csv"
REF = HERE / "code" / "mds1_reference" / "M4_PIP.csv"
w = {(r["rep"], r["setting"]): r for r in csv.DictReader(open(WOW))}
ref = {(r["rep"], r["setting"]): r for r in csv.DictReader(open(REF))}
keys = sorted(set(w) & set(ref))
out = {"matched_replicates": len(keys), "settings": {}}
assert all((w[k]["x"], w[k]["n"], w[k]["x.h"], w[k]["n.h"]) == (ref[k]["r_c"], ref[k]["n_c"], ref[k]["r_h"], ref[k]["n_h"]) for k in keys), "inputs differ"
out["same_inputs"] = True
for s in sorted({k[1] for k in keys}):
    ks = [k for k in keys if k[1] == s]
    d_psi = [abs((1 - float(w[k]["w_PIP"])) - float(ref[k]["psi"])) for k in ks]
    d_th = [abs(float(w[k]["theta_c_PIP"]) - float(ref[k]["theta_c_hat"])) for k in ks]
    out["settings"][s] = {"n": len(ks), "psi_identical": sum(d < 1e-9 for d in d_psi), "psi_within_one_grid_step": sum(d <= 0.02 + 1e-9 for d in d_psi),
                          "theta_c_identical": sum(d < 1e-6 for d in d_th), "max_abs_theta_c_diff": round(max(d_th), 6),
                          "mean_psi_reference": round(sum(float(ref[k]["psi"]) for k in ks) / len(ks), 4)}
out["note"] = "MDS-1 has little prior-data conflict (reference psi near 0), so this does not test the high-conflict case; see smoke_test.R (24/30 vs 20/80: exact psi 0.24, MC median 0.16)."
(HERE / "compare_wow_vs_mds1_reference.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
