# B1 runs/4: Tables 1-2 of Wang et al. (2019) from results/*.csv, compared with expected.json; writes summary.csv and
# actual.json (n_checks, n_passed, verdict, pass; every check with its value, the paper's, the limit and the gap).
#   python3 summarise.py
# A fresh run leaves results/*.csv (one file per chunk); they are packed into replicates.csv.gz, ps_squares.csv.gz and
# check_fast.csv, which is what the repository keeps and what is read when results/ is absent.
import csv, glob, gzip, json, math, statistics as st
exp = json.load(open("expected.json")); truth = json.load(open("truth.json"))
VERSIONS = {"R": "4.5.1 (Harvard Cannon, module R/4.5.1-fasrc01)", "psrwe": "3.2-2"}
def pack(files, out):
    rr = [r for f in files for r in csv.DictReader(open(f))]
    with (gzip.open(out, "wt", newline="", compresslevel=9) if out.endswith(".gz") else open(out, "w", newline="")) as g:
        w = csv.DictWriter(g, fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
def read(path): return list(csv.DictReader(gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path)))
if glob.glob("results/*_c[0-9][0-9].csv"):
    pack(sorted(glob.glob("results/*_c[0-9][0-9].csv")), "replicates.csv.gz")
    pack(sorted(glob.glob("results/ps_squares_*.csv")), "ps_squares.csv.gz")
    pack(["results/check_fast.csv"], "check_fast.csv")
rows = {}
for r in read("replicates.csv.gz"): rows.setdefault((r["config"], r["A"], r["strategy"]), []).append(r)
checks, summary = [], []
def add(name, ours, paper, lim):
    c = {"check": name, "ours": round(ours, 5), "paper": paper, "limit": round(lim, 5), "pass": abs(ours - paper) <= lim}
    if not c["pass"]: c["gap"] = round(abs(ours - paper) - lim, 5)
    checks.append(c)
for cfg, byA in exp["rows"].items():
    p = cfg.split("_")[2]; th = truth[p]["theta_continuous" if cfg.startswith("con") else "theta_binary"]
    for A, bys in byA.items():
        for strat, e in bys.items():
            rr = [r for r in rows.get((cfg, A, strat), []) if r["mean"] not in ("", "NA")]; R = len(rr)
            if R < 2: continue
            m = [float(r["mean"]) for r in rr]; err = [x - th for x in m]; sq = [x * x for x in err]
            wd = [float(r["hi"]) - float(r["lo"]) for r in rr]; cv = [float(r["lo"]) <= th <= float(r["hi"]) for r in rr]
            s = {"config": cfg, "A": A, "strategy": strat, "reps": R, "failed": len(rows.get((cfg, A, strat), [])) - R,
                 "mean": st.mean(m), "bias_x100": 100 * st.mean(err), "mse_x100": 100 * st.mean(sq), "width": st.mean(wd), "coverage": st.mean(cv),
                 "n0_trimmed": st.mean(float(r["n0_trimmed"]) for r in rr)}
            summary.append(s); k = math.sqrt(1 / 10000 + 1 / R); lab = f"{cfg}, A {A}, {strat}"
            add(lab + ": bias x 100", s["bias_x100"], e["bias_x100"], 0.005 + 3 * k * 100 * st.stdev(err))
            add(lab + ": MSE x 100", s["mse_x100"], e["mse_x100"], 0.005 + 3 * k * 100 * st.stdev(sq))
            add(lab + ": interval width", s["width"], e["width"], 0.005 + 3 * k * st.stdev(wd))
            pc = e["coverage"]; add(lab + ": coverage", s["coverage"], pc, 0.005 + 3 * k * math.sqrt(pc * (1 - pc)))
# the direct no-stratification / fixed-proportion posteriors against psrwe_powerp's Stan fit (check_fast.R): mean |z| <= 4;
# interval ends within 4 SE of a 2.5 % quantile, 4 x 2.67 sd sqrt(1/20000 + 1/32000) = 0.096 sd
for r in read("check_fast.csv"):
    lab = f"direct posterior = psrwe_powerp (Stan), {r['config']}, {r['strata']} strata, A {r['A']}"
    z = abs(float(r["z_mean"])); c = {"check": lab + ": mean (z)", "ours": round(z, 4), "paper": 0, "limit": 4, "pass": z <= 4}
    if not c["pass"]: c["gap"] = round(z - 4, 4)
    checks.append(c)
    e = max(abs(float(r["d_lo"])), abs(float(r["d_hi"]))); lim = 0.096 * float(r["post_sd"])
    add(lab + ": 95% interval ends", e, 0, lim)
# sensitivity, reported and not counted: Scenario I with squared terms in the PS (ps_squares.R)
sens, sq = [], {}
for r in read("ps_squares.csv.gz"): sq.setdefault((r["config"], r["A"], r["strategy"]), []).append(r)
for (cfg, A, strat), rr in sorted(sq.items()):
    err = [float(r["err"]) for r in rr]; e = exp["rows"][cfg][A][strat]
    lin = [s for s in summary if s["config"] == cfg and s["A"] == A and s["strategy"] == strat][0]
    sens.append({"config": cfg, "A": A, "strategy": strat, "reps": len(rr),
                 "bias_x100": [100 * st.mean(err), lin["bias_x100"], e["bias_x100"]], "mse_x100": [100 * st.mean([x * x for x in err]), lin["mse_x100"], e["mse_x100"]],
                 "width": [st.mean(float(r["width"]) for r in rr), lin["width"], e["width"]],
                 "coverage": [st.mean(r["cover"] == "TRUE" for r in rr), lin["coverage"], e["coverage"]],
                 "n0_trimmed": [st.mean(float(r["n0_trimmed"]) for r in rr), lin["n0_trimmed"], exp["n0_trimmed_table1"].get(cfg.replace("bin_", "con_"))]})
with open("summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0])); w.writeheader(); w.writerows(summary)
n = len(checks); np_ = sum(c["pass"] for c in checks)
verdict = "reproduced" if np_ == n else ("partly reproduced" if np_ else "not reproduced")
json.dump({"versions": VERSIONS, "n_checks": n, "n_passed": np_, "verdict": verdict, "pass": np_ == n, "rule": exp["pass_rule"],
           "summary": summary, "ps_with_squares_scenario_I": {"columns": "each value as [PS with squares, linear PS, paper]", "rows": sens}, "checks": checks}, open("actual.json", "w"), indent=1); open("actual.json", "a").write("\n")
print(f"B1 runs/4: {np_}/{n} -> {verdict}")
for c in checks:
    if not c["pass"]: print("  not passed:", c["check"], c["ours"], c["paper"], "limit", c["limit"])
