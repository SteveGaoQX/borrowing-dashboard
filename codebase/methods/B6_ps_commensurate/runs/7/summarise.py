"""B6 runs/7: every check of expected.json, from tau0_seeds.csv (item 5), engine_checks.json (items 1-3) and
oc_results.csv.gz (item 4: Cannon's results/oc_sc*.csv stacked). Writes oc_summary.csv and actual.json.

    cd codebase/methods/B6_ps_commensurate/runs/7 && python3 summarise.py
"""
import csv, glob, gzip, json, math, os, statistics as st
from collections import defaultdict

exp = json.load(open("expected.json"))
checks = []


def chk(criterion, ours, limit, ok=None):
    if ok is None:
        ok = ours <= limit
    c = {"criterion": criterion, "ours": ours if not isinstance(ours, float) else round(ours, 4), "limit": limit, "pass": bool(ok)}
    if not ok and isinstance(ours, (int, float)) and isinstance(limit, (int, float)):
        c["gap"] = round(ours - limit, 4)
    checks.append(c)


# item 5: runs/3 continuous tau -> 0, 10 Stan seeds
rows = list(csv.DictReader(open("tau0_seeds.csv")))
m = {(r["seed"], r["prior"]): r for r in rows}
seeds = sorted({r["seed"] for r in rows})
r2 = json.load(open("../2/actual.json"))["posterior"]["continuous"]
same = max(abs(float(m[("202", "normal0.001")]["mean"]) - r2["normal0.001"]["mean"]), abs(float(m[("202", "fullborrow")]["mean"]) - r2["fullborrow"]["mean"]))
chk("item 5: seed 202 reproduces runs/2-3 (normal0.001 and fullborrow posterior means), |difference|", same, 1e-6)
diffs = [float(m[(s, "normal0.001")]["mean"]) - float(m[(s, "fullborrow")]["mean"]) for s in seeds]
cm = [math.hypot(float(m[(s, "normal0.001")]["mcse"]), float(m[(s, "fullborrow")]["mcse"])) for s in seeds]
z1 = [abs(d) / c for d, c in zip(diffs, cm)]
pooled = st.mean(diffs); se = st.stdev(diffs) / math.sqrt(len(diffs))
chk("item 5: tau -> 0 vs fullborrow, 10 seeds pooled, |difference| in MC SE between seeds", abs(pooled) / se, 2)
item5 = {"seeds": [int(s) for s in seeds], "diff": [round(d, 5) for d in diffs], "z_single_seed": [round(z, 3) for z in z1],
         "divergent_of_20000": [int(m[(s, "normal0.001")]["divergent"]) for s in seeds],
         "sd_between_seeds": round(st.stdev(diffs), 5), "median_reported_mcse": round(st.median(cm), 5),
         "ratio": round(st.stdev(diffs) / st.median(cm), 2), "pooled_diff": round(pooled, 5), "pooled_se": round(se, 5)}

# items 1-3
ec = json.load(open("engine_checks.json"))
i1 = ec["item1"]
chk("item 1: tau_fixed 1e8 vs pooled glm, |posterior mean - MLE| in MLE-SE", i1["tau_fixed_1e8_vs_pooled_glm"]["diff_in_mle_se"], 0.1)
chk("item 1: tau_fixed 1e-8 vs separate-intercept glm, |posterior mean - MLE| in MLE-SE", i1["tau_fixed_1e_8_vs_separate_glm"]["diff_in_mle_se"], 0.1)
chk("item 1: tau estimated, Gamma(0.5, 2), vs the stored prototype result, |difference| in combined MC SE", i1["tau_random_vs_stored_prototype"]["z"], 2)
fits = [i1[k] for k in i1] + [ec["item2"][k] for k in ec["item2"] if k != "scale"]
chk("items 1-2: divergent transitions, all engine_checks fits", sum(int(f["divergent"]) for f in fits), 0)

# item 4: OC of the tau prior, runs/4 replicates
res = defaultdict(list)
for r in csv.DictReader(gzip.open("oc_results.csv.gz", "rt")):     # results/oc_sc*.csv from Cannon, stacked
    res[(int(r["scenario"]), r["method"])].append(r)
drift = {1: 1, 2: 1.5, 3: 2, 4: 1 / 1.5}
summary = []
for (sc, meth), rr in sorted(res.items()):
    n = len(rr); rej = sum(int(r["reject"]) for r in rr) / n; mean = st.mean(float(r["mean"]) for r in rr)
    summary.append({"scenario": sc, "driftOR": round(drift[(sc - 1) % 4 + 1], 4), "truth": "null" if sc <= 4 else "alternative",
                    "method": meth, "reps": n, "reject": rej, "reject_mcse": math.sqrt(rej * (1 - rej) / n), "mean": mean,
                    "mean_mcse": st.stdev(float(r["mean"]) for r in rr) / math.sqrt(n), "empirical_sd": st.stdev(float(r["mean"]) for r in rr),
                    "mean_post_sd": st.mean(float(r["sd"]) for r in rr), "tau_median": st.median(float(r["tau_median"]) for r in rr),
                    "max_rhat": max(float(r["rhat"]) for r in rr), "divergent": sum(int(r["divergent"]) for r in rr),
                    "seconds": st.mean(float(r["seconds"]) for r in rr)})
S = {(s["scenario"], s["method"]): s for s in summary}
priors = ["gamma_0.001_0.001", "gamma_0.5_0.125", "gamma_0.5_2"]
for sc in sorted({s["scenario"] for s in summary}):
    nb, fb = S[(sc, "noborrow")], S[(sc, "fullborrow")]
    for p in priors:
        x = S[(sc, p)]
        for key, mc in (("reject", "reject_mcse"), ("mean", "mean_mcse")):
            lo, hi = sorted([nb[key], fb[key]]); tol = 2 * math.hypot(x[mc], max(nb[mc], fb[mc]))
            ok = lo - tol <= x[key] <= hi + tol
            c = {"criterion": f"item 4: sc{sc} (driftOR {x['driftOR']}, {x['truth']}), {p}: {key} between noborrow and fullborrow within 2 MC SE",
                 "ours": round(x[key], 4), "limit": [round(lo - tol, 4), round(hi + tol, 4)], "pass": ok}
            if not ok:
                c["gap"] = round(x[key] - (lo - tol if x[key] < lo - tol else hi + tol), 4)
            checks.append(c)
if summary:
    chk("item 4: divergent transitions, all fits", sum(s["divergent"] for s in summary), 0)
    keys = list(summary[0])
    with open("oc_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(summary)

assert len(checks) == exp["n_checks"], (len(checks), exp["n_checks"])
n_ok = sum(c["pass"] for c in checks)
out = {"item5_tau0_seeds": item5, "items1_3": ec, "item4_oc": "oc_summary.csv", "rule_checks": checks, "n_checks": len(checks),
       "n_passed": n_ok, "verdict": "passed" if n_ok == len(checks) else ("partly passed" if n_ok else "not passed"),
       "pass": n_ok == len(checks)}
json.dump(out, open("actual.json", "w"), indent=1, ensure_ascii=False)
for c in checks:
    if not c["pass"]:
        print("not passed:", c["criterion"], c["ours"], c["limit"])
print(f"B6 runs/7: {n_ok}/{len(checks)} checks -> {out['verdict'].upper()}")
