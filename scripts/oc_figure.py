"""Summarise examples/oc_demo/*.oc.json into one figure (type I error / power, coverage, RMSE, mean weight) and a CSV."""
import glob, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from dynborrow import REPO_ROOT

rows = []
for f in sorted(glob.glob(str(REPO_ROOT / "examples" / "oc_demo" / "*.oc.json"))):
    d = json.load(open(f)); sc = d["scenario"]
    eff = round(sc["p_treatment"] - sc["p_control"], 2); shift = round(sc["historical"][0]["p"] - sc["p_control"], 2)
    for r in d["results"]:
        rows.append({"scenario": sc["scenario_id"], "effect": eff, "hist_shift": shift, "config": r["config_id"], "method": r["method_id"], "reps": r["fitted"],
                     "rejection_rate": r["rejection_rate"], "rejection_mc_se": r["rejection_mc_se"], "rejection_is": r["rejection_is"],
                     "coverage": r["coverage_rd"], "coverage_mc_se": r["coverage_mc_se"], "bias": r["bias_rd"], "rmse": r["rmse_rd"],
                     "width": r["mean_interval_width"], "mean_weight": r.get("mean_weight"), "weight_definition": r.get("weight_definition")})
df = pd.DataFrame(rows)
out = REPO_ROOT / "examples" / "oc_demo" / "oc_summary.csv"; df.to_csv(out, index=False); print(df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
if df.empty: raise SystemExit("no OC results yet")
configs = list(dict.fromkeys(df["config"]))
order = {s: (df[df.scenario == s].effect.iloc[0], df[df.scenario == s].hist_shift.iloc[0]) for s in df["scenario"].unique()}
scen = sorted(order, key=lambda s: order[s])
labels = {s: f"effect {order[s][0]:+.2f}\nhist. {order[s][1]:+.2f}" for s in scen}
fig, axes = plt.subplots(2, 2, figsize=(13, 8.5)); axes = axes.ravel()
metrics = [("rejection_rate", "P(declare superiority) — type I error (effect 0) / power (effect 0.15)"), ("coverage", "95% interval coverage of the true RD"), ("rmse", "RMSE of the RD posterior mean"), ("mean_weight", "mean borrowing weight (definitions differ by method)")]
w = 0.8 / len(configs)
for ax, (m, title) in zip(axes, metrics):
    for i, c in enumerate(configs):
        sub = df[df.config == c].set_index("scenario").reindex(scen)
        vals = sub[m].astype(float).values
        err = sub[m + "_mc_se"].values if (m + "_mc_se") in sub else None
        ax.bar([x + i * w for x in range(len(scen))], vals, width=w, label=c, yerr=err, capsize=2 if err is not None else 0)
    ax.set_xticks([x + 0.4 - w / 2 for x in range(len(scen))]); ax.set_xticklabels([labels[s] for s in scen], fontsize=8)
    for k in range(1, len(scen)):
        if order[scen[k]][0] != order[scen[k - 1]][0]:
            ax.axvline(k - 0.1 - w / 2, color="#bbb", lw=0.8)
    ax.set_title(title, fontsize=9); ax.grid(axis="y", alpha=0.3)
    if m == "rejection_rate": ax.axhline(0.025, color="#888", ls=":", lw=1)
    if m == "coverage": ax.axhline(0.95, color="#888", ls=":", lw=1); ax.set_ylim(0.6, 1.0)
axes[0].legend(fontsize=7, loc="upper left")
reps_note = ", ".join(f"{c}: {int(df[df.config==c].reps.min())}" for c in configs)
fig.suptitle("Operating characteristics by simulation — binary endpoint, n_t = 60, n_c = 30, three historical control studies of n = 100, p_c = 0.30,\n"
             f"decision rule P(RD > 0) > 0.975; hist. = true historical rate minus p_c; replicates: {reps_note}; error bars = Monte Carlo SE", fontsize=9)
fig.tight_layout(); fig.savefig(REPO_ROOT / "docs" / "figures" / "oc_demo.png", dpi=160); print("figure written")
