"""B2 runs/8: jk against cjk SEs (results.csv.gz) and the inverse_distance allocation check (invdist.csv).

    cd codebase/methods/B2_pscl/runs/8 && python3 summarise_cjk.py      writes cjk_summary.csv and actual.json

Per cell and total_borrow: bias, empirical SD, mean SE / empirical SD, coverage of the 95 % Wald interval, one-sided
rejection (type I error under the null cell, power under the alternative), for jk and cjk on the same replicates.
Then every check of expected.json, with pass and the gap of each failed one.
"""
import csv, gzip, json, math
from collections import defaultdict

z = 1.959963984540054
exp = json.load(open("expected.json"))


def num(v):
    try:
        return float(v)
    except ValueError:
        return float("nan")


rows = defaultdict(list)
for r in csv.DictReader(gzip.open("results.csv.gz", "rt")):
    rows[(r["cell"], int(float(r["total_borrow"])))].append(r)
truth = {c: json.load(open(f"cells/{c}.spec.json"))["truth"]["risk_difference"] for c, _ in rows}

summary, checks = [], []
for (cell, A), rr in sorted(rows.items()):
    t = truth[cell]
    assert sorted(int(r["rep"]) for r in rr) == list(range(1, 1001)), (cell, A)
    rd = [num(r["rd"]) for r in rr]; m = sum(rd) / len(rd)
    sd = math.sqrt(sum((x - m) ** 2 for x in rd) / (len(rd) - 1))
    s = dict(cell=cell, total_borrow=A, reps=len(rr), truth=t, bias=m - t, empirical_sd=sd)
    for k in ("jk", "cjk"):
        p = [(num(r["rd"]), num(r[f"se_{k}"])) for r in rr]
        p = [(x, e) for x, e in p if math.isfinite(e)]
        cov = sum(abs(x - t) <= z * e for x, e in p) / len(p); mse = sum(e for _, e in p) / len(p)
        s.update({f"nan_se_{k}": len(rr) - len(p), f"mean_se_{k}": mse, f"se_over_sd_{k}": mse / sd, f"coverage_{k}": cov,
                  f"{'power' if 'alt' in cell else 'type1'}_{k}": sum(x - z * e > 0 for x, e in p) / len(p)})
        half = 2 * math.sqrt(0.95 * 0.05 / len(p)); lim = [round(0.95 - half, 4), round(0.95 + half, 4)]
        ok = lim[0] <= cov <= lim[1]
        checks.append(dict(criterion=f"{cell}, A = {A}, {k}: coverage of the 95 % Wald interval within 2 MC SE of 0.95",
                           ours=round(cov, 4), limit=lim, **({"pass": True} if ok else {"pass": False, "gap": round(cov - (lim[0] if cov < lim[0] else lim[1]), 4)})))
    d = max(abs(num(r["rd"]) - num(r["rd_cjk"])) for r in rr)
    checks.append(dict(criterion=f"{cell}, A = {A}: jk and cjk give the same estimate (max |difference| <= 1e-12)", ours=d, limit=1e-12, **({"pass": True} if d <= 1e-12 else {"pass": False, "gap": d - 1e-12})))
    s["mean_seconds_cjk"] = sum(num(r["seconds_cjk"]) for r in rr) / len(rr)
    summary.append(s)

for r in csv.DictReader(open("invdist.csv")):
    if r["allocation"] != "inverse_distance":
        continue
    v = round(float(r["ignored_borrowing"]), 3)
    checks.append(dict(criterion=f"{r['dataset']}, {r['n_strata']} strata, inverse_distance, A = 40: borrowing in strata psrwe ignores (< 10 external controls) is 0",
                       ours=v, limit=0, **({"pass": True} if v == 0 else {"pass": False, "gap": v})))

assert len(checks) == exp["n_checks"], (len(checks), exp["n_checks"])
keys = list(dict.fromkeys(k for s in summary for k in s))
with open("cjk_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(summary)
n_ok = sum(c["pass"] for c in checks)
out = dict(summary=summary, rule_checks=checks, n_checks=len(checks), n_passed=n_ok,
           verdict="passed" if n_ok == len(checks) else ("partly passed" if n_ok else "not passed"), pass_=n_ok == len(checks))
out["pass"] = out.pop("pass_")
json.dump(out, open("actual.json", "w"), indent=1)
for s in summary:
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()})
for c in checks:
    if not c["pass"]:
        print("FAIL", c["criterion"], c["ours"], c["limit"])
print(f"B2 runs/8: {n_ok}/{len(checks)} checks -> {out['verdict'].upper()}")
