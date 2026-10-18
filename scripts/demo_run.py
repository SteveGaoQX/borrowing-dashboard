"""Deterministic demo: run the example plan on the example datasets, store run records under examples/runs/, draw figures."""
import json, shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from dynborrow import EXAMPLES_DIR, REPO_ROOT
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister

FIG = REPO_ROOT / "docs" / "figures"; FIG.mkdir(parents=True, exist_ok=True)
reg = MethodRegister()


def forest_png(results, quantity, path, title, truth=None):
    ok = [r for r in results if r["status"] == "ok"]
    labels = [f"{r['config_id']}" for r in ok][::-1]
    means = [r["estimates"][quantity]["mean"] for r in ok][::-1]
    lo = [r["estimates"][quantity]["interval"]["lower"] for r in ok][::-1]
    hi = [r["estimates"][quantity]["interval"]["upper"] for r in ok][::-1]
    w = [(r["borrowing"].get("weight") or {}).get("value") for r in ok][::-1]
    fig, ax = plt.subplots(figsize=(7.5, 0.45 * len(ok) + 1.6))
    ax.errorbar(means, range(len(ok)), xerr=[[m - l for m, l in zip(means, lo)], [h - m for h, m in zip(hi, means)]], fmt="o", color="#1f5fa8", capsize=3)
    for i, (m, ww) in enumerate(zip(means, w)):
        ax.annotate(f"{m:.3f}" + (f"  w={ww:.2f}" if ww is not None else ""), (hi[i], i), xytext=(6, -3), textcoords="offset points", fontsize=8, color="#444")
    if quantity == "risk_difference":
        ax.axvline(0, color="#888", ls=":")
    if truth is not None:
        ax.axvline(truth, color="#c0392b", ls="--", lw=1, label="truth")
        ax.legend(loc="lower right", fontsize=8)
    ax.set_yticks(range(len(ok))); ax.set_yticklabels(labels); ax.set_xlabel(quantity.replace("_", " ") + " (posterior mean, 95% equal-tailed credible interval)")
    ax.set_title(title, fontsize=10); ax.grid(axis="x", alpha=0.3); fig.tight_layout(); fig.savefig(path, dpi=160); plt.close(fig)


for name in ["synthetic_concordant_v1", "synthetic_conflict_v1", "rbest_as_placebo"]:
    ds_path = EXAMPLES_DIR / "datasets" / f"{name}.json"; ds = json.loads(ds_path.read_text())
    plan = example_plan(ds, status="confirmed", include_sensitivity=(name != "rbest_as_placebo"), dataset_dir=ds_path.parent)
    plan["confirmation"] = {"confirmed_by": "demo", "confirmed_at": "2026-10-17T20:00:00", "plan_hash": "demo"}
    out = EXAMPLES_DIR / "runs" / name
    if out.exists(): shutil.rmtree(out)
    rec = run_plan(plan, ds, reg, out_root=EXAMPLES_DIR / "runs", workers=3, dataset_dir=ds_path.parent)
    (EXAMPLES_DIR / "runs" / rec.run_id).rename(out)
    ok = sum(r["status"] == "ok" for r in rec.results)
    print(f"{name}: {ok}/{len(rec.results)} ok")
    for r in rec.results:
        if r["status"] == "ok":
            rd = r["estimates"]["risk_difference"]; pc = r["estimates"]["p_control"]; w = r["borrowing"].get("weight") or {}
            ess = {x["definition"]: round(x["value"], 1) for x in r["borrowing"].get("prior_ess", []) if x.get("value") is not None}
            print(f"  {r['config_id']:<16} p_c {pc['mean']:.3f} [{pc['interval']['lower']:.3f},{pc['interval']['upper']:.3f}]  RD {rd['mean']:+.3f} [{rd['interval']['lower']:+.3f},{rd['interval']['upper']:+.3f}]  P(RD>0)={r['decision_probabilities'][0]['posterior_probability']:.3f}  w={w.get('value', float('nan')):.3f} ({w.get('definition','')})  ESS={ess}  {('WARN: ' + r['warnings'][0][:60]) if r.get('warnings') else ''}")
        else:
            print(f"  {r['config_id']:<16} FAILED {r['error'][:200]}")
    truth = (ds.get("provenance") or {}).get("truth") or {}
    t_rd = (truth.get("p_treatment") - truth.get("p_control")) if truth.get("p_treatment") is not None else None
    forest_png(rec.results, "risk_difference", FIG / f"{name}_rd.png", f"{ds.get('title', name)} — risk difference", truth=t_rd)
    forest_png(rec.results, "p_control", FIG / f"{name}_pc.png", f"{ds.get('title', name)} — control response rate", truth=truth.get("p_control"))
print("figures:", sorted(p.name for p in FIG.glob("*.png")))
