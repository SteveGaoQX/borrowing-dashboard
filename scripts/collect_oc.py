"""Fetch a finished OC grid from the cluster (or read a local directory), write examples/oc_full/<grid>/oc_summary.csv and figures.
Usage: python scripts/collect_oc.py grid_v1 [--remote /scratch4/yxu70/qgao13/borrowing-oc/grid_v1] [--host rockfish] [--local-only]"""
import argparse, glob, json, subprocess, tarfile, io
from pathlib import Path
import pandas as pd
from dynborrow import REPO_ROOT

ap = argparse.ArgumentParser()
ap.add_argument("grid")
ap.add_argument("--remote", default=None)
ap.add_argument("--host", default="rockfish")
ap.add_argument("--local-only", action="store_true")
a = ap.parse_args()
dest = REPO_ROOT / "examples" / "oc_full" / a.grid; dest.mkdir(parents=True, exist_ok=True)
if not a.local_only:
    remote = a.remote or f"/scratch4/yxu70/qgao13/borrowing-oc/{a.grid}"
    p = subprocess.run(["ssh", "-o", "BatchMode=yes", a.host, f"cd {remote} && tar -czf - *.oc.json"], capture_output=True)
    if p.returncode != 0:
        raise SystemExit(f"fetch failed: {p.stderr.decode(errors='replace')[-500:]}")
    with tarfile.open(fileobj=io.BytesIO(p.stdout), mode="r:gz") as tar:
        tar.extractall(dest, filter="data")
rows = []
for f in sorted(glob.glob(str(dest / "*.oc.json"))):
    d = json.load(open(f)); sc = d["scenario"]
    eff = round(sc["p_treatment"] - sc["p_control"], 2); shift = round(sc["historical"][1]["p"] - sc["p_control"], 2)
    for r in d["results"]:
        rows.append({"scenario": sc["scenario_id"], "n_control": sc["n_control"], "history": sc.get("design", {}).get("history", "homog"),
                     "effect": eff, "hist_shift": shift, "config": r["config_id"], "method": r["method_id"], "reps": r["fitted"], "failed": r["failed"],
                     "rejection_rate": r["rejection_rate"], "rejection_mc_se": r["rejection_mc_se"], "rejection_is": r["rejection_is"],
                     "coverage": r["coverage_rd"], "coverage_mc_se": r["coverage_mc_se"], "bias": r["bias_rd"], "rmse": r["rmse_rd"],
                     "width": r["mean_interval_width"], "mean_weight": r.get("mean_weight"), "weight_definition": r.get("weight_definition"),
                     "seconds": r["seconds"]})
df = pd.DataFrame(rows)
if df.empty:
    raise SystemExit("no results")
df.to_csv(dest / "oc_summary.csv", index=False)
print(f"{df.scenario.nunique()} scenarios, {len(df)} rows -> {dest.relative_to(REPO_ROOT)}/oc_summary.csv")
# headline tables: type I error and power by method x shift, per (n_control, history)
for (n_c, hist), sub in df.groupby(["n_control", "history"]):
    for kind in ("type_I_error", "power"):
        t = sub[sub.rejection_is == kind].pivot_table(index="config", columns="hist_shift", values="rejection_rate")
        if not t.empty:
            print(f"\n{kind}  n_control={n_c}  history={hist}  (rows: configuration, columns: historical shift)")
            print(t.round(3).to_string())
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    configs = list(dict.fromkeys(df["config"])); shifts = sorted(df.hist_shift.unique())
    for metric, ylab, ref in (("rejection_rate", "P(declare superiority)", 0.025), ("coverage", "95% interval coverage", 0.95), ("rmse", "RMSE of RD estimate", None)):
        panels = sorted(df.groupby(["n_control", "history", "effect"]).groups.keys())
        fig, axes = plt.subplots(2, len(panels) // 2, figsize=(4.2 * len(panels) // 2, 7), sharey=(metric != "rmse")); axes = axes.ravel()
        for ax, key in zip(axes, panels):
            sub = df[(df.n_control == key[0]) & (df.history == key[1]) & (df.effect == key[2])]
            for c in configs:
                s = sub[sub.config == c].sort_values("hist_shift")
                ax.errorbar(s.hist_shift, s[metric], yerr=s[metric + "_mc_se"] if metric + "_mc_se" in s else None, marker="o", ms=3, lw=1, capsize=2, label=c)
            if ref is not None and (metric != "rejection_rate" or key[2] == 0): ax.axhline(ref, color="#888", ls=":", lw=1)
            ax.set_title(f"n_c={key[0]}, history {key[1]}, effect {key[2]:+.2f}", fontsize=9); ax.grid(alpha=0.3); ax.set_xlabel("historical shift")
        axes[0].set_ylabel(ylab); axes[0].legend(fontsize=7)
        fig.suptitle(f"{ylab} by historical shift; {int(df.reps.min())}-{int(df.reps.max())} replicates per point; error bars = Monte Carlo SE", fontsize=10)
        fig.tight_layout(); fig.savefig(dest / f"oc_{metric}.png", dpi=150); plt.close(fig)
    print("figures:", ", ".join(f"oc_{m}.png" for m in ("rejection_rate", "coverage", "rmse")))
except Exception as e:  # figures are a convenience; the CSV is the deliverable
    print("figure step skipped:", e)
