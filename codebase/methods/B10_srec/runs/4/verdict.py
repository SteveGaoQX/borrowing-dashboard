"""B10 runs/4: pass / verdict over every number read from the paper's Figures 1 and 2.

    cd codebase/methods/B10_srec/runs/4 && python3 verdict.py      (after summarise_figure1.R and summarise_figure2.R)

A plotted value is matched when |ours - paper| <= reading error + 2 Monte Carlo SE of ours:
  Figure 1 (x 10 scale): reading error 0.1; MC SE of the bias from the replicates (mcse_bias_x10), of SE and RMSE
  SE / sqrt(2 (n - 1)).
  Figure 2: reading error 0.02; MC SE sqrt(p (1 - p) / n). Power is the two-sided test of theta = -0.3 (CHECK.md).
Adds rule_checks, n_checks, n_passed, verdict and pass to actual.json (Figure 1) and actual_figure2.json (Figure 2).
"""
import csv, json, math

name = {"aipw": "AIPW", "acw": "ACW", "adapt": "selective"}


def finish(path, checks, rule):
    a = json.load(open(path))
    n = sum(c["pass"] for c in checks)
    for k in ("rule", "rule_checks", "n_checks", "n_passed", "verdict", "pass"):
        a.pop(k, None)
    a.update(rule=rule, rule_checks=checks, n_checks=len(checks), n_passed=n,
             verdict="reproduced" if n == len(checks) else ("partly reproduced" if n else "not reproduced"),
             **{"pass": n == len(checks)})
    json.dump(a, open(path, "w"), indent=2); open(path, "a").write("\n")
    print(f"{path}: {n}/{len(checks)} -> {a['verdict']}")
    return checks


def check(label, ours, paper, tol):
    ok = abs(ours - paper) <= tol
    c = {"criterion": label, "ours": round(ours, 4), "paper": paper, "tolerance": round(tol, 4), "pass": ok}
    if not ok:
        c["gap"] = round(abs(ours - paper) - tol, 4)
    return c


f1 = []
for r in csv.DictReader(open("figure1_comparison.csv")):
    n = int(r["n"]); s = float(r["se_x10"]); mc_s = s / math.sqrt(2 * (n - 1))
    lab = f"Fig. 1, setting {r['setting']}, N0 {r['N0']}, {name[r['method']]}"
    f1.append(check(lab + ": |bias| x10", float(r["abs_bias_x10"]), float(r["paper_bias_x10"]), 0.1 + 2 * float(r["mcse_bias_x10"])))
    f1.append(check(lab + ": SE x10", s, float(r["paper_se_x10"]), 0.1 + 2 * mc_s))
    f1.append(check(lab + ": RMSE x10", float(r["rmse_x10"]), float(r["paper_rmse_x10"]), 0.1 + 2 * mc_s))
finish("actual.json", f1, "|ours - paper| <= 0.1 (reading error, x 10 scale) + 2 MC SE")

f2 = []
for r in csv.DictReader(open("figure2_comparison.csv")):
    n = int(r["n"]); lab = f"Fig. 2, setting {r['setting']}, N0 {r['N0']}, {name[r['method']]}"
    for k, pk in (("type1", "paper_type1"), ("coverage", "paper_coverage"), ("power_twosided", "paper_power")):
        p = float(r[k]); f2.append(check(f"{lab}: {k.split('_')[0]}", p, float(r[pk]), 0.02 + 2 * math.sqrt(p * (1 - p) / n)))
finish("actual_figure2.json", f2, "|ours - paper| <= 0.02 (reading error) + 2 MC SE, MC SE = sqrt(p (1 - p) / 500)")

for c in f1 + f2:
    if not c["pass"]:
        print("  not:", c["criterion"], c["ours"], "paper", c["paper"], "gap", c["gap"])
