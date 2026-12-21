"""B10 runs/5: every check of expected.json from formulas.csv and selection_sim.csv. Writes summary.csv, actual.json.

    cd codebase/methods/B10_srec/runs/5 && python3 summarise.py
"""
import csv, json, math, statistics as st
from collections import defaultdict

exp = json.load(open("expected.json")); checks = []
z = 1.959963984540054


def add(criterion, ours, limit, ok, gap=None):
    c = {"criterion": criterion, "ours": ours, "limit": limit, "pass": bool(ok)}
    if not ok:
        c["gap"] = gap
    checks.append(c)


f = list(csv.DictReader(open("formulas.csv")))
m1 = max(abs(float(r["d_aipw"])) for r in f); m2 = max(abs(float(r["d_acw_code_r"])) for r in f)
add("our AIPW = srEC AIPW, max |difference|, 40 data sets", m1, 1e-10, m1 <= 1e-10, m1 - 1e-10)
add("our ACW (Eq. 2, srEC's r) = srEC ACW, max |difference|, 40 data sets", m2, 1e-8, m2 <= 1e-8, m2 - 1e-8)
paper_r = {b: [abs(float(r["d_acw_paper_r"])) / float(r["srEC_sd_acw"]) for r in f if r["bias_share"] == b] for b in ("0", "0.3")}
paper_r = {b: {"median_SE": round(st.median(v), 3), "max_SE": round(max(v), 3)} for b, v in paper_r.items()}

s = defaultdict(list)
for r in csv.DictReader(open("selection_sim.csv")):
    s[r["scenario"]].append(r)
summary = []
for name in ("none", "bias2", "bias05"):
    rr = s[name]; n = len(rr); row = {"scenario": name, "reps": n}
    for est, sd in (("aipw", "sd_aipw"), ("acw", "sd_acw"), ("final", "sd_final"), ("acw_paper_r", None)):
        x = [float(r[est]) - 1 for r in rr]; b = st.mean(x); mc = st.stdev(x) / math.sqrt(n)
        row[f"bias_{est}"] = round(b, 4); row[f"mcse_bias_{est}"] = round(mc, 4); row[f"emp_sd_{est}"] = round(st.stdev(x), 4)
        if sd:
            cov = sum(abs(float(r[est]) - 1) <= z * float(r[sd]) for r in rr) / n; row[f"coverage_{est}"] = round(cov, 4)
            row[f"mean_se_{est}"] = round(st.mean(float(r[sd]) for r in rr), 4)
            if est in ("aipw", "final"):
                lab = {"aipw": "AIPW", "final": "selective (ACW.final)"}[est]
                add(f"{name}: {lab} |bias| <= 2 MC SE", round(abs(b), 4), round(2 * mc, 4), abs(b) <= 2 * mc, round(abs(b) - 2 * mc, 4))
                lo, hi = 0.95 - 2 * math.sqrt(0.95 * 0.05 / n), 0.95 + 2 * math.sqrt(0.95 * 0.05 / n)
                add(f"{name}: {lab} coverage within 2 MC SE of 0.95", round(cov, 4), [round(lo, 4), round(hi, 4)], lo <= cov <= hi,
                    round(cov - (lo if cov < lo else hi), 4))
    nb = [int(r["n_bad"]) for r in rr]; kb = [int(r["kept_bad"]) for r in rr]; k = [int(r["kept"]) for r in rr]
    row["kept_mean"] = round(st.mean(k), 1)
    row["kept_good_share"] = round(st.mean((ki - bi) / (300 - ni) for ki, bi, ni in zip(k, kb, nb)), 3)
    row["kept_bad_share"] = round(st.mean(bi / ni for bi, ni in zip(kb, nb)), 3) if sum(nb) else None
    row["r_code_median"] = round(st.median(float(r["r_code"]) for r in rr), 3); row["r_paper_median"] = round(st.median(float(r["r_paper"]) for r in rr), 3)
    summary.append(row)

# why ACW.final under-covers (reported, not checks): coverage by number of ECs kept; the covariance fix; r and w after selection
diag = {}
for name in ("none", "bias2", "bias05"):
    rr = s[name]; d = {}
    for lab, sub in (("kept_1", [r for r in rr if int(r["kept"]) == 1]), ("kept_2plus", [r for r in rr if int(r["kept"]) >= 2])):
        d[lab] = {"reps": len(sub), "coverage_final": round(sum(abs(float(r["final"]) - 1) <= z * float(r["sd_final"]) for r in sub) / len(sub), 3),
                  "mean_se_final": round(st.mean(float(r["sd_final"]) for r in sub), 4), "emp_sd_final": round(st.stdev(float(r["final"]) for r in sub), 4)}
    d["corr_final_aipw"] = round(st.correlation([float(r["final"]) for r in rr], [float(r["aipw"]) for r in rr]), 4)
    diag[name] = d
try:
    fx = defaultdict(list)
    for r in csv.DictReader(open("final_se_check.csv")):
        fx[r["scenario"]].append(r)
    for name, rr in fx.items():
        same = max(abs(float(r["final"]) - float(t["final"])) for r, t in zip(rr, s[name]))
        diag[name]["covariance_fix"] = {"reps": len(rr), "max_diff_final_vs_selection_sim": same,
            "coverage_final": round(sum(abs(float(r["final"]) - 1) <= z * float(r["sd_final"]) for r in rr) / len(rr), 3),
            "coverage_final_fix": round(sum(abs(float(r["final_fix"]) - 1) <= z * float(r["sd_final_fix"]) for r in rr) / len(rr), 3),
            "mean_se_final_fix": round(st.mean(float(r["sd_final_fix"]) for r in rr), 4)}
except FileNotFoundError:
    pass
try:
    rp = defaultdict(list)
    for r in csv.DictReader(open("r_post.csv")):
        rp[r["scenario"]].append(r)
    for name, rr in rp.items():
        two = [r for r in rr if int(r["kept"]) >= 2]
        diag[name]["after_selection"] = {"reps": len(rr), "reps_kept_2plus": len(two),
            **{f"median_{k}": round(st.median(float(r[k]) for r in two), 3) for k in ("r_all", "w_all", "r_kept", "w_kept")}}
except FileNotFoundError:
    pass
try:
    pv = defaultdict(list)
    for r in csv.DictReader(open("paper_variants.csv")):
        pv[(r["scenario"], r["variant"])].append(r)
    for (name, v), rr in sorted(pv.items()):
        nb = [int(r["n_bad"]) for r in rr]; kb = [int(r["kept_bad"]) for r in rr]; k = [int(r["kept"]) for r in rr]
        diag[name].setdefault("paper_variants", {})[v] = {"reps": len(rr), "kept_mean": round(st.mean(k), 1),
            "kept_good_share": round(st.mean((ki - bi) / (300 - ni) for ki, bi, ni in zip(k, kb, nb)), 3),
            "kept_bad_share": round(st.mean(bi / ni for bi, ni in zip(kb, nb)), 3) if sum(nb) else None,
            "bias_final": round(st.mean(float(r["final"]) - 1 for r in rr), 4), "emp_sd_final": round(st.stdev(float(r["final"]) for r in rr), 4),
            "mean_se_final": round(st.mean(float(r["sd_final"]) for r in rr), 4),
            "coverage_final": round(sum(abs(float(r["final"]) - 1) <= z * float(r["sd_final"]) for r in rr) / len(rr), 3),
            "mean_se_lasso": round(st.mean(float(r["sd_lasso"]) for r in rr), 4),
            "coverage_lasso": round(sum(abs(float(r["lasso"]) - 1) <= z * float(r["sd_lasso"]) for r in rr) / len(rr), 3)}
except FileNotFoundError:
    pass

assert len(checks) == exp["n_checks"], (len(checks), exp["n_checks"])
keys = list(summary[0]); w = csv.DictWriter(open("summary.csv", "w", newline=""), fieldnames=keys); w.writeheader(); w.writerows(summary)
n_ok = sum(c["pass"] for c in checks)
out = {"acw_paper_r_vs_srEC": paper_r, "summary": summary, "final_under_coverage": diag, "rule_checks": checks, "n_checks": len(checks), "n_passed": n_ok,
       "verdict": "passed" if n_ok == len(checks) else ("partly passed" if n_ok else "not passed"), "pass": n_ok == len(checks)}
json.dump(out, open("actual.json", "w"), indent=1)
for k, v in diag.items(): print(k, v)
for r in summary: print(r)
for c in checks:
    if not c["pass"]: print("not passed:", c["criterion"], c["ours"], c["limit"])
print(f"B10 runs/5: {n_ok}/{len(checks)} -> {out['verdict']}")
