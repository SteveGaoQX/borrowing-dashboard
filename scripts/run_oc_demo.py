"""Kickoff OC demo: 4 scenarios (null/alternative x concordant/conflicting history), fast methods 500 reps, rMAP fewer."""
import json, subprocess, sys
from pathlib import Path
from dynborrow import ENGINES_DIR, REPO_ROOT

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 500
rmap_reps = int(sys.argv[2]) if len(sys.argv) > 2 else 100
shifts = tuple(float(x) for x in sys.argv[3].split(",")) if len(sys.argv) > 3 else (0.0, 0.20)
seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 7
out_dir = REPO_ROOT / "examples" / "oc_demo"; out_dir.mkdir(parents=True, exist_ok=True)
base_cfgs = [
    {"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}},
    {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}},
    {"config_id": "pp_a0_0.5", "method_id": "PP_FIXED", "params": {"a0": 0.5, "engine": "analytic"}},   # the demo's engine (default now hdbayes)
    {"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "grid_size": 1001, "engine": "quadrature"}},   # the grid's engine (binary default now hdbayes)
    {"config_id": "sam_d0.15", "method_id": "SAM", "params": {"delta": 0.15, "informative_prior": "pooled_beta"}},
    {"config_id": "rmap_w0.2", "method_id": "RMAP", "params": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}, "robust_weight": 0.2, "n_components": 3, "mcmc": {"chains": 2, "iter": 2000, "warmup": 500}}},
]
scenarios = []
for eff in (0.0, 0.15):
    for shift in shifts:
        sid = f"pc0.30_eff{eff:.2f}_shift{shift:+.2f}".replace("+", "p").replace("-", "m")
        scenarios.append({"scenario_id": sid, "seed": seed0 + len(scenarios), "reps": reps, "reps_by_method": {"RMAP": rmap_reps},
                          "n_treatment": 60, "n_control": 30, "p_treatment": 0.30 + eff, "p_control": 0.30,
                          "historical": [{"study_id": f"H{i+1}", "n": 100, "p": 0.30 + shift} for i in range(3)],
                          "configurations": base_cfgs,
                          "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}},
                          "execution": {"n_draws": 4000, "credible_level": 0.95}, "rule": {"threshold": 0.0, "probability": 0.975}})
for sc in scenarios:
    spec = out_dir / f"{sc['scenario_id']}.spec.json"; spec.write_text(json.dumps(sc, indent=1))
    out = out_dir / f"{sc['scenario_id']}.oc.json"
    print("==", sc["scenario_id"], flush=True)
    subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "simulate.R"), "--spec", str(spec), "--out", str(out)], cwd=str(ENGINES_DIR), check=False)
print("done")
