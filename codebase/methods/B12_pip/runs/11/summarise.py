"""B12 runs/11: merge the exact OC parts, check them against runs/9's simulation, and summarise against the other
methods of grid_v1 (runs/9/oc_comparison.csv). Writes exact_oc.csv, summary.csv and actual.json.

    python3 summarise.py
"""
import csv, glob, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = [r for f in sorted(glob.glob(os.path.join(HERE, "parts", "*.csv"))) for r in csv.DictReader(open(f))]
for r in rows:
    for k in ("alpha", "rejection_rate", "bias_rd", "rmse_rd", "mean_weight", "share_conflict_flagged", "dropped_mass"):
        r[k] = float(r[k])
rows.sort(key=lambda r: (r["scenario"], r["weak"], r["alpha"]))
with open(os.path.join(HERE, "exact_oc.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

grid = list(csv.DictReader(open(os.path.join(HERE, "..", "9", "oc_comparison.csv"))))
sim = {(r["scenario"], r["config_id"]): r for r in grid}

# 1. exact PIP (alpha 0.05, Beta(1, 1)) against the simulated PIP of runs/9, same scenarios
val = []
for r in rows:
    if r["config_id"] != "pip_a0.05_u":
        continue
    s = sim[(r["scenario"], "pip_a0.05")]
    p, q = r["rejection_rate"], float(s["rejection_rate"])
    se = math.sqrt(max(p * (1 - p), 1e-4) / 1000)
    val.append(dict(scenario=r["scenario"], exact=p, simulated=q, z=(q - p) / se,
                    weight_exact=r["mean_weight"], weight_simulated=float(s["mean_weight"])))
max_z = max(abs(v["z"]) for v in val)
mean_z = sum(v["z"] for v in val) / len(val)
max_wdiff = max(abs(v["weight_exact"] - v["weight_simulated"]) for v in val)

# 2. summary per configuration and current-control size
SHIFTS = ("m0.20", "m0.10", "p0.00", "p0.10", "p0.20")
def table(get, configs, label):
    out = []
    for c in configs:
        for nc in (30, 60):
            t = {h: [get(f"nc{nc}_{h}_eff0.00_shift{s}", c, "rejection_rate") for s in SHIFTS] for h in ("homog", "hetero")}
            out.append(dict(config=c, source=label, n_control=nc,
                            type1_shift0=get(f"nc{nc}_homog_eff0.00_shiftp0.00", c, "rejection_rate"),
                            type1_m0_10=t["homog"][1], type1_m0_20=t["homog"][0],
                            type1_max=max(max(v) for v in t.values()),
                            power_shift0=get(f"nc{nc}_homog_eff0.15_shiftp0.00", c, "rejection_rate"),
                            power_m0_10=get(f"nc{nc}_homog_eff0.15_shiftm0.10", c, "rejection_rate"),
                            rmse_null_shift0=get(f"nc{nc}_homog_eff0.00_shiftp0.00", c, "rmse_rd"),
                            weight_shift0=get(f"nc{nc}_homog_eff0.00_shiftp0.00", c, "mean_weight"),
                            weight_m0_10=get(f"nc{nc}_homog_eff0.00_shiftm0.10", c, "mean_weight")))
    return out
ex = {(r["scenario"], r["config_id"]): r for r in rows}
pip_cfgs = list(dict.fromkeys(r["config_id"] for r in rows))
other = [c for c in dict.fromkeys(r["config_id"] for r in grid)]
summ = table(lambda sc, c, k: ex[(sc, c)][k], pip_cfgs, "exact") + \
       table(lambda sc, c, k: float(sim[(sc, c)][k]), other, "grid_v1 simulation (runs/9)")
for s in summ:
    for k, v in s.items():
        if isinstance(v, float):
            s[k] = round(v, 4)
with open(os.path.join(HERE, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)

port = json.load(open(os.path.join(HERE, "port_check.json")))
checks = [
    dict(criterion="the Python port's p(psi) equals the engine's pip_pvalue_binary, 1,500 random cases, within 1e-12",
         ours=port["max_abs_diff"], pass_=port["pass"]),
    dict(criterion="exact rejection rates of PIP (alpha 0.05, Beta(1, 1)) agree with runs/9's simulation, 40 scenarios, |z| <= 3",
         ours=round(max_z, 2), pass_=max_z <= 3),
    dict(criterion="dropped historical mass below 1e-9 in every scenario", ours=max(r["dropped_mass"] for r in rows),
         pass_=max(r["dropped_mass"] for r in rows) < 1e-9)]
for c in checks:
    c["pass"] = bool(c.pop("pass_"))
ok = all(c["pass"] for c in checks)
act = dict(checks=checks, n_checks=len(checks), n_passed=sum(c["pass"] for c in checks),
           verdict="passed" if ok else "not passed", pass_=ok,
           validation=dict(max_abs_z=round(max_z, 2), mean_z=round(mean_z, 3), max_weight_difference=round(max_wdiff, 4),
                           by_scenario=val),
           summary=summ)
act["pass"] = act.pop("pass_")
json.dump(act, open(os.path.join(HERE, "actual.json"), "w"), indent=1)
print(f"checks {act['n_passed']}/{act['n_checks']}: port {port['max_abs_diff']:.2g}; simulation max |z| {max_z:.2f} "
      f"(mean z {mean_z:.2f}); weight difference {max_wdiff:.4f}")
for nc in (30, 60):
    print(f"\nn_control {nc}: config | type I shift 0, -0.10, -0.20, max | power shift 0 | weight shift 0, -0.10")
    for s in summ:
        if s["n_control"] == nc:
            print(f"{s['config']:18s} {s['type1_shift0']:.3f} {s['type1_m0_10']:.3f} {s['type1_m0_20']:.3f} {s['type1_max']:.3f} | "
                  f"{s['power_shift0']:.3f} | {s['weight_shift0']:.2f} {s['weight_m0_10']:.2f}")
