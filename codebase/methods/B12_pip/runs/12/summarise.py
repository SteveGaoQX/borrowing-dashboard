"""B12 runs/12: merge the exact continuous OC, check the limits against continuous_v1's simulation, summarise against the
other methods (known-SD homog3 block of examples/oc_full/continuous_v1/oc_summary.csv). Writes exact_oc.csv,
summary.csv and actual.json.

    python3 summarise.py <path to examples/oc_full/continuous_v1/oc_summary.csv>
"""
import csv, glob, json, math, os, sys
import exact_oc_normal as e

HERE = os.path.dirname(os.path.abspath(__file__))
rows = [r for f in sorted(glob.glob(os.path.join(HERE, "parts", "*.csv"))) for r in csv.DictReader(open(f))]
for r in rows:
    for k in ("drift_sd", "effect_sd", "alpha", "rejection_rate", "bias", "rmse", "mean_weight", "share_conflict_flagged"):
        r[k] = float(r[k])
    r["n_control"] = int(r["n_control"])
rows.sort(key=lambda r: (r["config_id"], r["n_control"], r["effect_sd"], r["drift_sd"]))
with open(os.path.join(HERE, "exact_oc.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

sim = [r for r in csv.DictReader(open(sys.argv[1])) if r["current_sd"] == "true" and r["history"] == "homog3"]
def sim_get(nc, d, eff, cfg):
    for r in sim:
        if int(r["n_control"]) == nc and abs(float(r["hist_shift_sd"]) - d) < 1e-9 and abs(float(r["effect_sd"]) - eff) < 1e-9 and r["config"] == cfg:
            return float(r["rejection_rate"])

# check: the limits psi = 0 (full pooling) and psi = 1 (no borrowing, weak = vague) against the simulation
lim = []
for nc in (20, 50):
    for d in (-0.5, -0.25, 0.0):
        for eff in (0.0, 0.4):
            fp = e.scenario_oc(nc, d, eff, 1e-300, "v")["rejection_rate"]
            q = sim_get(nc, d, eff, "full_pool")
            lim.append(dict(n_control=nc, drift_sd=d, effect_sd=eff, method="full_pool", exact=fp, simulated=q,
                            z=(q - fp) / math.sqrt(max(fp * (1 - fp), 1e-4) / 2000)))
nb = e.scenario_oc(20, 0.0, 0.0, 1.5, "v")["rejection_rate"]
q = sim_get(20, 0.0, 0.0, "no_borrow")
lim.append(dict(n_control=20, drift_sd=0.0, effect_sd=0.0, method="no_borrow", exact=nb, simulated=q,
                z=(q - nb) / math.sqrt(nb * (1 - nb) / 2000)))
max_z = max(abs(x["z"]) for x in lim)

DR = (-1, -0.75, -0.5, -0.375, -0.25, -0.125, 0, 0.125, 0.25, 0.375, 0.5, 0.75, 1)
ex = {(r["config_id"], r["n_control"], r["drift_sd"], r["effect_sd"]): r for r in rows}
summ = []
for cfg in dict.fromkeys(r["config_id"] for r in rows):
    for nc in (20, 50):
        t = [ex[(cfg, nc, float(d), 0.0)]["rejection_rate"] for d in DR]
        summ.append(dict(config=cfg, source="exact", n_control=nc, type1_m0_5=t[2], type1_m0_25=t[4], type1_0=t[6],
                         type1_max=max(t), drift_at_max=DR[t.index(max(t))],
                         power_0=ex[(cfg, nc, 0.0, 0.4)]["rejection_rate"],
                         weight_0=ex[(cfg, nc, 0.0, 0.0)]["mean_weight"], weight_m0_5=ex[(cfg, nc, -0.5, 0.0)]["mean_weight"]))
for cfg in dict.fromkeys(r["config"] for r in sim):
    for nc in (20, 50):
        t = [sim_get(nc, float(d), 0.0, cfg) for d in DR]
        summ.append(dict(config=cfg, source="continuous_v1 simulation, known SD", n_control=nc, type1_m0_5=t[2], type1_m0_25=t[4],
                         type1_0=t[6], type1_max=max(t), drift_at_max=DR[t.index(max(t))], power_0=sim_get(nc, 0.0, 0.4, cfg),
                         weight_0="", weight_m0_5=""))
for s in summ:
    for k, v in s.items():
        if isinstance(v, float):
            s[k] = round(v, 4)
with open(os.path.join(HERE, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)

wow = json.load(open(os.path.join(HERE, "wow_check.json")))
port = json.load(open(os.path.join(HERE, "port_check.json")))
checks = [
    dict(criterion="the Python p(psi) equals the engine's pip_pvalue_normal in random cases, within 1e-8", ours=port["max_abs_diff"],
         pass_=port["max_abs_diff"] <= 1e-8),
    dict(criterion="the psi = 0 and psi = 1 limits agree with continuous_v1's simulated full_pool / no_borrow, |z| <= 3",
         ours=round(max_z, 2), pass_=max_z <= 3)]
for c in checks:
    c["pass"] = bool(c.pop("pass_"))
ok = all(c["pass"] for c in checks)
json.dump(dict(checks=checks, n_checks=len(checks), n_passed=sum(c["pass"] for c in checks),
               verdict="passed" if ok else "not passed", **{"pass": ok}, limits=lim, wow_vs_exact=wow, summary=summ),
          open(os.path.join(HERE, "actual.json"), "w"), indent=1)
print(f"checks {sum(c['pass'] for c in checks)}/{len(checks)}: port {port['max_abs_diff']:.2g}, limits max |z| {max_z:.2f}; "
      f"WOW equal to exact in {wow['share_equal']:.2f} of case x seed")
for nc in (20, 50):
    print(f"\nn_c {nc}: config | type I -0.5, -0.25, 0, max (at) | power 0 | weight 0, -0.5")
    for s in summ:
        if s["n_control"] == nc:
            print(f"{s['config']:16s} {s['type1_m0_5']:.3f} {s['type1_m0_25']:.3f} {s['type1_0']:.3f} {s['type1_max']:.3f} ({s['drift_at_max']}) | "
                  f"{s['power_0']:.3f} | {s['weight_0']} {s['weight_m0_5']}")
