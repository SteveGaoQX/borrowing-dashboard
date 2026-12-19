# B3 runs/3: Tables 4-7 of Chen et al. (2024) from results/*.csv, compared with expected.json; writes summary.csv and
# actual.json (n_checks, n_passed, verdict, pass; every check with its value, the paper's, the limit and the gap).
#   python3 summarise.py
# A fresh run leaves results/*.csv (one file per chunk); they are packed into replicates.csv.gz (42,000 rows) and
# check_fastjk.csv, which is what the repository keeps and what is read when results/ is absent.
import csv, glob, gzip, json, math, statistics as st
exp = json.load(open("expected.json")); truth = json.load(open("truth.json"))
VERSIONS = {"R": "4.5.1 (Harvard Cannon, module R/4.5.1-fasrc01)", "psrwe": "3.2-2", "run_by": "run_cannon.slurm (test partition)"}  # results/ came from this run
def pack(files, out, opener):
    rr = [r for f in files for r in csv.DictReader(open(f))]; fields = []
    for r in rr: fields += [k for k in r if k not in fields]
    with opener(out, "wt", newline="") as g:
        w = csv.DictWriter(g, fieldnames=fields, restval=""); w.writeheader(); w.writerows(rr)
if glob.glob("results/*_c*.csv"):
    pack(sorted(glob.glob("results/*_c*.csv")), "replicates.csv.gz", lambda f, m, newline: gzip.open(f, m, newline=newline, compresslevel=9))
    pack(sorted(glob.glob("results/check_*.csv")), "check_fastjk.csv", open)
rows = {}
for r in csv.DictReader(gzip.open("replicates.csv.gz", "rt", newline="")):
    rows.setdefault(r["config"], []).append(r)
Z = 1.959963984540054
checks, summary = [], []
def add(name, ours, paper, limit):
    ok = abs(ours - paper) <= limit
    c = {"check": name, "ours": round(ours, 5), "paper": paper, "limit": round(limit, 5), "pass": ok}
    if not ok: c["gap"] = round(abs(ours - paper) - limit, 5)
    checks.append(c)
for name, e in exp["rows"].items():
    rr = [r for r in rows.get(name, []) if r["failed"] == "0"]; R = len(rr)
    if R == 0: continue
    th = truth["theta_true"]["alt" if "A" in name.split("_")[0] else "null"]
    km = [float(r["km"]) for r in rr]; err = [x - th for x in km]; sq = [x * x for x in err]
    s = {"config": name, "reps": R, "failed": len(rows[name]) - R, "theta_hat": st.mean(km), "bias_x100": 100 * st.mean(err),
         "mse_x100": 100 * st.mean(sq), "mean_borrowed": st.mean(float(r["n_borrow"]) for r in rr)}
    add(f"{name}: mean estimate", s["theta_hat"], e["theta_hat"], 0.0005 + 3 * math.sqrt(2) * st.stdev(km) / math.sqrt(R))
    add(f"{name}: bias x 100", s["bias_x100"], e["bias_x100"], 0.0005 + 3 * math.sqrt(2) * 100 * st.stdev(err) / math.sqrt(R))
    add(f"{name}: MSE x 100", s["mse_x100"], e["mse_x100"], 0.0005 + 3 * math.sqrt(2) * 100 * st.stdev(sq) / math.sqrt(R))
    # jackknife = psrwe "sjk"; conventional = psrwe "naive" (the package; its KM variance is survfit's infinitesimal
    # jackknife when weights are fractional). Also kept: the conventional variances as Appendix A writes them (conv_).
    for test, key in (("km_test", "km"), ("logrank_test", "lrk"), ("rmst_test", "rmst")):
        for var, col in (("jackknife", "jk_"), ("conventional", "naive_")):
            rate = sum(abs(float(r[key])) > Z * float(r[col + key]) for r in rr) / R
            p = e[test][var]; s[f"{test}_{var}"] = rate
            add(f"{name}: {test.replace('_', ' ')} rejection rate, {var} variance", rate, p, 3 * math.sqrt(p * (1 - p) * (1 / 3000 + 1 / R)))
        s[f"{test}_appendix_formula"] = sum(abs(float(r[key])) > Z * float(r["conv_" + key]) for r in rr) / R
    if name not in ("S0N", "S0A"): s["max_psrwe_minus_fast"] = max(float(r["psrwe_minus_fast"]) for r in rr)
    summary.append(s)
for sc in ("S2", "S3"):
    add(f"Table 3: external-control survival at 1 year, {sc}", truth["S_external"][sc], exp["table3_external_S1"][sc], 0.0015)
chk = list(csv.DictReader(open("check_fastjk.csv")))
if chk:
    worst = max(max(float(r["theta"]), float(r["se_jk"]), float(r["se_conv_lrk"])) for r in chk)
    checks.append({"check": f"fast jackknife = psrwe sjk and naive on {len(chk)} full-size data sets", "max_abs_diff": worst, "limit": 1e-10, "pass": worst <= 1e-10})
with open("summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0].keys()) + ["max_psrwe_minus_fast"]); w.writeheader(); [w.writerow(s) for s in summary]
n = len(checks); np_ = sum(c["pass"] for c in checks)
verdict = "reproduced" if np_ == n else ("partly reproduced" if np_ else "not reproduced")
out = {"versions": VERSIONS, "n_checks": n, "n_passed": np_, "verdict": verdict, "pass": np_ == n, "rule": exp["pass_rule"], "truth": truth, "summary": summary, "checks": checks}
json.dump(out, open("actual.json", "w"), indent=1); open("actual.json", "a").write("\n")
print(f"B3 runs/3: {np_}/{n} -> {verdict}")
for c in checks:
    if not c["pass"]: print("  not passed:", c["check"], c.get("ours"), c.get("paper"), "limit", c.get("limit"))
