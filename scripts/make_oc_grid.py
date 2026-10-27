"""Write the operating-characteristics grid as simulate.R spec files (task 3.4).

Grid (40 scenarios): effect {0, +0.15} x historical shift {-0.20, -0.10, 0, +0.10, +0.20} x history design
{3 studies of 100 at the same rate; 3 studies of 100 spread +-0.05 around the shifted rate} x current control size {30, 60}
(treatment arm twice the control arm). Every scenario runs the same 9 configurations: the two anchors, fixed power prior
a0 = 0.5, normalized power prior, SAM (delta 0.15), robust MAP (w = 0.2), test-then-pool (alpha 0.05), commensurate prior,
discount prior (Weibull).
History mode (2026-10-27): fixed (the default for new grids) uses each study's count x = round(n p) unchanged in every
replicate, so the OC are conditional on that history; redraw draws the counts from p in every replicate, as grid_v1 did
(reproduce it with --history-mode redraw). docs/design/OC_CONTINUOUS.md explains the difference.
Usage: python scripts/make_oc_grid.py [--reps 1000] [--out examples/oc_full/specs] [--limit N] [--history-mode fixed|redraw]"""
import argparse, json
from pathlib import Path
from dynborrow import REPO_ROOT

ap = argparse.ArgumentParser()
ap.add_argument("--reps", type=int, default=1000)
ap.add_argument("--out", default="examples/oc_full/specs")
ap.add_argument("--limit", type=int, default=0, help="write only the first N scenarios (smoke runs)")
ap.add_argument("--seed", type=int, default=2026, help="per-scenario seeds are seed + index; keep small (simulate.R derives replicate seeds as seed*1000 + i)")
ap.add_argument("--history-mode", choices=("fixed", "redraw"), default="fixed", help="fixed: counts x = round(n p) used as observed; redraw: redrawn from p in every replicate (grid_v1)")
a = ap.parse_args()
out = REPO_ROOT / a.out; out.mkdir(parents=True, exist_ok=True)

configurations = [
    {"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {}},
    {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {}},
    {"config_id": "pp_a0_0.5", "method_id": "PP_FIXED", "params": {"a0": 0.5}},
    {"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "grid_size": 1001}},
    {"config_id": "sam_d0.15", "method_id": "SAM", "params": {"delta": 0.15, "informative_prior": "pooled_beta"}},
    {"config_id": "rmap_w0.2", "method_id": "RMAP", "params": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}, "robust_weight": 0.2,
                                                              "mcmc": {"chains": 2, "iter": 2000, "warmup": 500}}},
    {"config_id": "ttp_a0.05", "method_id": "TEST_THEN_POOL", "params": {"alpha_test": 0.05, "test": "chisq"}},
    {"config_id": "commensurate", "method_id": "COMMENSURATE", "params": {"tau_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                                                                         "mcmc": {"chains": 2, "iter": 1500, "warmup": 500, "adapt_delta": 0.95}}},
    {"config_id": "discount_weibull", "method_id": "DISCOUNT_PRIOR", "params": {"discount_function": "weibull", "alpha_max": 1}},
]
p_c = 0.30
scenarios = []
for n_c in (30, 60):
    for design in ("homog", "hetero"):
        for eff in (0.0, 0.15):
            for shift in (-0.20, -0.10, 0.0, 0.10, 0.20):
                offsets = (0.0, 0.0, 0.0) if design == "homog" else (-0.05, 0.0, 0.05)
                sid = f"nc{n_c}_{design}_eff{eff:.2f}_shift{shift:+.2f}".replace("+", "p").replace("-", "m")
                scenarios.append({
                    "scenario_id": sid, "seed": a.seed + len(scenarios), "reps": a.reps,
                    "n_treatment": 2 * n_c, "n_control": n_c, "p_treatment": round(p_c + eff, 4), "p_control": p_c,
                    "history_mode": a.history_mode,
                    "historical": [{"study_id": f"H{i+1}", "n": 100, "p": round(p_c + shift + o, 4),
                                    **({"x": round(100 * (p_c + shift + o))} if a.history_mode == "fixed" else {})} for i, o in enumerate(offsets)],
                    "design": {"history": design, "note": "hetero = study rates spread -0.05/0/+0.05 around the shifted rate"},
                    "configurations": configurations,
                    "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                                 "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}},
                    "execution": {"n_draws": 4000, "credible_level": 0.95}, "rule": {"threshold": 0.0, "probability": 0.975}})
if a.limit:
    scenarios = scenarios[:a.limit]
for sc in scenarios:
    (out / f"{sc['scenario_id']}.spec.json").write_text(json.dumps(sc, indent=1))
(out / "index.txt").write_text("\n".join(sc["scenario_id"] for sc in scenarios) + "\n")
print(f"{len(scenarios)} specs in {out.relative_to(REPO_ROOT) if out.is_relative_to(REPO_ROOT) else out} (reps {a.reps}, history {a.history_mode}); index.txt lists them in array order")
