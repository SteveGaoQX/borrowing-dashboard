"""Summarise examples/oc_demo_pscl/*.oc.json into oc_pscl_summary.csv and docs/figures/oc_pscl.png."""
import glob
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from dynborrow import REPO_ROOT

OUT = REPO_ROOT / "examples" / "oc_demo_pscl"
rows = []
for f in sorted(glob.glob(str(OUT / "*.oc.json"))):
    d = json.loads(Path(f).read_text())
    c = d["cell"]
    for r in d["results"]:
        rd, pc = r["rd"], r["p_control"]
        rows.append({"cell": c["cell_id"], "scenario": c["scenario"], "effect": "zero_effect" if c["gamma"] == 0 else "alternative",
                     "true_rd": c["truth"]["risk_difference"], "true_p_control": c["truth"]["p_control"], "external_p_control": c["truth"]["external_p_control"],
                     "config": r["config_id"], "method": r["method_id"], "total_borrow": r.get("total_borrow"), "reps": rd["fitted"],
                     "rd_bias": rd["bias"], "rd_rmse": rd["rmse"], "rd_sd": rd["sd_estimate"], "rd_coverage": rd["coverage"], "rd_coverage_mc_se": rd["coverage_mc_se"],
                     "rejection_rate": rd["rejection_rate"], "rejection_mc_se": rd["rejection_mc_se"], "rd_interval_width": rd["mean_interval_width"],
                     "pc_bias": pc["bias"], "pc_rmse": pc["rmse"], "pc_coverage": pc["coverage"],
                     "se_over_sd_rd": (r["mean_se_rd"] / rd["sd_estimate"]) if r.get("mean_se_rd") else None,
                     "mean_borrowed": r.get("mean_borrowed"), "mean_trimmed_frac": r.get("mean_trimmed_frac"), "failed": r.get("failed", 0)})
df = pd.DataFrame(rows)
if df.empty:
    raise SystemExit("no OC results yet")
df.to_csv(OUT / "oc_pscl_summary.csv", index=False)

SCEN = {"balanced": ("#2a78d6", "o"), "imbalanced": ("#eb6834", "s"), "poor_overlap": ("#1baf7a", "^"),
        "imbalanced_drift": ("#eda100", "D"), "imbalanced_drift_neg": ("#e87ba4", "v")}
X_NB, X_FP = -30, 130  # anchor positions, set apart from the total_borrow axis
panels = [("zero_effect", "pc_bias", "bias of p_control (null cells)", 0.0),
          ("zero_effect", "rejection_rate", "type I error, one-sided 2.5% (true RD = 0)", 0.025),
          ("alternative", "rejection_rate", "power (logit effect 0.7, true RD ≈ 0.15)", None),
          ("zero_effect", "rd_coverage", "95% interval coverage of the true RD (null)", 0.95),
          ("alternative", "rd_rmse", "RMSE of the RD estimate (alternative)", None),
          ("zero_effect", "se_over_sd_rd", "PSCL: mean SE / empirical SD of RD (null)", 1.0)]
fig, axes = plt.subplots(2, 3, figsize=(14, 8.2))
for ax, (eff, metric, title, ref) in zip(axes.ravel(), panels):
    for scen, (color, marker) in SCEN.items():
        sub = df[(df.scenario == scen) & (df.effect == eff)]
        ps = sub[sub.method == "PSCL"].sort_values("total_borrow")
        ax.plot(ps.total_borrow, ps[metric], color=color, marker=marker, lw=2, ms=7, label=scen.replace("_", " "))
        if metric != "se_over_sd_rd":
            for x, m in ((X_NB, "NO_BORROW"), (X_FP, "FULL_POOL")):
                v = sub.loc[sub.method == m, metric]
                if len(v):
                    ax.plot([x], [v.item()], marker=marker, ms=8, mfc="white", mec=color, mew=2, ls="none")
    if ref is not None:
        ax.axhline(ref, color="#888", ls=":", lw=1)
    ticks = [0, 25, 50, 100] if metric == "se_over_sd_rd" else [X_NB, 0, 25, 50, 100, X_FP]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["no\nborrow" if t == X_NB else "full\npool" if t == X_FP else str(t) for t in ticks], fontsize=8)
    if metric != "se_over_sd_rd":
        for x in (-15, 115):
            ax.axvline(x, color="#ddd", lw=0.8)
    ax.set_xlabel("PSCL total_borrow (external controls' worth)", fontsize=8)
    ax.set_title(title, fontsize=9)
    ax.grid(axis="y", alpha=0.3)
    ax.tick_params(labelsize=8)
axes[0, 0].legend(fontsize=7, loc="upper left", title="scenario", title_fontsize=7)
n_reps = max(json.loads(Path(f).read_text())["reps"] for f in glob.glob(str(OUT / "*.oc.json"))); max_failed = int(df.failed.max())
fig.suptitle("PSCL operating characteristics — n_t = 100, n_c = 50, 300 external controls, 4 covariates, 5 PS strata, allocation by overlap.\n"
             f"Filled markers: PSCL; hollow: Bayesian anchors on the same replicates (Beta(1,1), P(RD > 0) > 0.975). {n_reps} replicates per cell ({max_failed} or fewer failed PSCL fits); "
             "truth = marginal rates over the current-trial covariate distribution", fontsize=9)
fig.tight_layout()
for path in (REPO_ROOT / "docs" / "figures" / "oc_pscl.png", OUT / "oc_pscl.png"):
    fig.savefig(path, dpi=160)
print(df[["cell", "config", "rd_bias", "rd_rmse", "rd_coverage", "rejection_rate", "pc_bias", "se_over_sd_rd", "mean_borrowed", "mean_trimmed_frac"]]
      .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
