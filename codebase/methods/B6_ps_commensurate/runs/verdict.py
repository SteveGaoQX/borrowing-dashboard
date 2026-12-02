"""B6: the overall verdict of a run, from every rule in its expected.json.

    cd codebase/methods/B6_ps_commensurate/runs && python3 verdict.py <k>      (k = 1, 2, 3, 6; after the run's own script)

Reads <k>/actual.json (runs/3: ../2/actual.json, where runs/2's script writes the tau -> 0 and tau -> large fits) and
adds to <k>/actual.json: rule_checks (one entry per rule and endpoint: criterion, ours, limit, pass, gap = ours - limit when
not passed), n_checks, n_passed, verdict ("passed" when every check passes, otherwise "partly passed" or "not passed")
and pass (true only when every check passes).
"""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
k = sys.argv[1]
rd = lambda f: json.load(open(os.path.join(here, f)))
def chk(criterion, ours, limit):
    p = ours <= limit
    return {"criterion": criterion, "ours": round(ours, 4), "limit": limit, "pass": p, "gap": None if p else round(ours - limit, 4)}
eps = ["binary", "continuous", "survival"]
checks = []
if k == "1":
    out = rd("1/actual.json")
    for ep in eps:
        for t, x in out[ep]["targets"].items():
            checks.append(chk(f"{ep}, {x['precision_prior']}: posterior mean of theta, psBayesborrow (reweighted) vs psborrow2, |difference| in combined MCSE", x["z_mean"], 2))
            checks.append(chk(f"{ep}, {x['precision_prior']}: posterior SD of theta, |difference| in combined MCSE", x["z_sd"], 2))
elif k == "2":
    out = rd("2/actual.json")
    for ep in eps:
        for m in ("noborrow", "fullborrow"):
            checks.append(chk(f"{ep}, {m}: |posterior mean - MLE| in MLE-SE", out["checks"][ep]["runs2"][m]["diff_in_mle_se"], 0.1))
elif k == "3":
    a = rd("2/actual.json")
    out = {"source": "fits written by ../2/run.R (../2/actual.json, checks.<endpoint>.runs3); divergences by scale: divscan_binary.json",
           "tau0_vs_fullborrow": {ep: a["checks"][ep]["runs3"]["normal0.001_vs_fullborrow"] for ep in eps},
           "tau_large_vs_separate_intercepts": {ep: a["checks"][ep]["runs3"]["cauchy1000_vs_separate_intercepts"] for ep in eps}}
    # continuous tau -> 0: one seed is not enough (rstan's MC SE is 2.7 x too small under these divergences, runs/7):
    # the 10 Stan seeds of ../7/tau0_seeds.csv (seed 202 = the run above) pooled, MC SE from the spread between seeds
    import csv, statistics
    rows = list(csv.DictReader(open(os.path.join(here, "7", "tau0_seeds.csv"))))
    m = {(r["seed"], r["prior"]): float(r["mean"]) for r in rows}
    diffs = [m[(sd, "normal0.001")] - m[(sd, "fullborrow")] for sd in sorted({r["seed"] for r in rows})]
    pooled = statistics.mean(diffs); se = statistics.stdev(diffs) / len(diffs) ** 0.5
    out["tau0_vs_fullborrow"]["continuous"]["pooled_10_seeds"] = {"diff": round(pooled, 5), "se_between_seeds": round(se, 5),
        "z": round(abs(pooled) / se, 4), "single_seed_diff": [round(x, 4) for x in diffs], "source": "../7/tau0_seeds.csv"}
    for ep in eps:
        r3 = a["checks"][ep]["runs3"]
        if ep == "continuous":
            checks.append(chk(f"{ep}, tau -> 0 (half-normal 1e-3) vs fullborrow: |difference| in MC SE, 10 Stan seeds pooled (MC SE between seeds)", abs(pooled) / se, 2))
        else:
            checks.append(chk(f"{ep}, tau -> 0 (half-normal 1e-3) vs fullborrow: |difference| in MC SE", abs(r3["normal0.001_vs_fullborrow"]["z_mcse"]), 2))
        checks.append(chk(f"{ep}, tau -> large (half-Cauchy 1e3) vs the separate-intercept MLE: |posterior mean - MLE| in MLE-SE",
                          r3["cauchy1000_vs_separate_intercepts"]["diff_in_mle_se"], 0.1))
elif k == "6":
    out = rd("6/actual.json")
    for ep in ("binary", "survival"):
        for m in ("none", "full"):
            checks.append(chk(f"{ep}, borrowing_{m} vs {'weighted ' if m == 'full' else ''}MLE: |posterior mean - MLE| in MLE-SE",
                              out[ep]["fences"][m]["diff_in_mle_se"], 0.1))
        for h, b in out[ep]["commensurate_between_fences"].items():
            checks.append({"criterion": f"{ep}, {h}: posterior mean between borrowing_none and borrowing_full, within 2 combined MCSE",
                           "ours": b, "limit": True, "pass": b, "gap": None})
else:
    sys.exit("k must be 1, 2, 3 or 6")
n = sum(c["pass"] for c in checks)
for key in ("rule_checks", "n_checks", "n_passed", "verdict", "pass"):
    out.pop(key, None)
out.update({"rule_checks": checks, "n_checks": len(checks), "n_passed": n,
            "verdict": "passed" if n == len(checks) else ("partly passed" if n else "not passed"), "pass": n == len(checks)})
json.dump(out, open(os.path.join(here, k, "actual.json"), "w"), indent=2, ensure_ascii=False)
open(os.path.join(here, k, "actual.json"), "a").write("\n")
print(f"B6 runs/{k}: {n}/{len(checks)} checks -> {out['verdict'].upper()}")
for c in checks:
    if not c["pass"]:
        print(f"  not passed: {c['criterion']}: {c['ours']} (limit {c['limit']})")
