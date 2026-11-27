"""Write the operating-characteristics grid as simulate.R spec files (task 3.4).

Grid (40 scenarios): effect {0, +0.15} x historical shift {-0.20, -0.10, 0, +0.10, +0.20} x history design
{3 studies of 100 at the same rate; 3 studies of 100 spread +-0.05 around the shifted rate} x current control size {30, 60}
(treatment arm twice the control arm). Every scenario runs the same 10 configurations: the two anchors, fixed power prior
a0 = 0.5, normalized power prior, SAM (delta 0.15), robust MAP (w = 0.2), test-then-pool (alpha 0.05), commensurate prior,
discount prior (Weibull), and PIP (alpha 0.05; added 2026-11-27, its grid_v1 results are in codebase/methods/B12_pip/runs/9).
History mode (2026-10-27): fixed (the default for new grids) uses each study's count x = round(n p) unchanged in every
replicate, so the OC are conditional on that history; redraw draws the counts from p in every replicate, as grid_v1 did
(reproduce it with --history-mode redraw). docs/design/OC_CONTINUOUS.md explains the difference.
Usage: python scripts/make_oc_grid.py [--reps 1000] [--out examples/oc_full/specs] [--limit N] [--history-mode fixed|redraw]

--calibration (2026-10-31, the fair-start benchmark, Track S, docs/design/BENCHMARK_TRACK_S_BINARY.md): the screening
grid instead. Histories come from the history bank (scripts/make_history_bank.py), the first --k of each design;
--experiment conditional (drift from each history's realized pooled rate) or repeated (drift from the population rate
0.30); every scenario runs the hyperparameter ladders of calibration_configurations() (src/dynborrow/sim/track_s_binary.py:
power prior a0, robust MAP robust weight, SAM delta and prior odds, test-then-pool alpha, discount prior Weibull scale,
NPP Beta(1, b), commensurate T, each ending in its zero-borrowing limit, and the trial-only reference family no_borrow
with its posterior-probability threshold on a ladder) under the null at the window drifts -0.5 .. +0.5 SD in steps of
SD / 8 and with the effect 0.4 SD at drift 0, on the screening seed stream. A history whose window leaves the declared
domain is skipped and listed in refused.csv. Writes <out>/specs.jsonl, index.txt, refused.csv and prefit_specs.jsonl
(one RMAP-only spec per history for engines/exec/prefit_map.R); scripts/calibrate_oc.py selects, scripts/certify_calibration.py
certifies and evaluates.
Usage: python scripts/make_oc_grid.py --calibration [--reps 2000] [--out examples/oc_full/specs_track_s_binary]
           [--designs homog3,hetero3,single1] [--k 30] [--experiment conditional|repeated] [--n-control 20,50] [--configs ids]"""
import argparse, csv, json
from pathlib import Path
from dynborrow import REPO_ROOT
from dynborrow.sim import track_s_binary as ts

calibration_configurations = ts.calibration_configurations   # the Track-S ladders (mirrors make_oc_grid_continuous.py)

CONFIGURATIONS = [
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
    {"config_id": "pip_a0.05", "method_id": "PIP", "params": {"alpha": 0.05, "psi_step": 0.02}},
]
P_C = 0.30


def legacy_scenarios(reps: int, seed: int, history_mode: str) -> list:
    scenarios = []
    for n_c in (30, 60):
        for design in ("homog", "hetero"):
            for eff in (0.0, 0.15):
                for shift in (-0.20, -0.10, 0.0, 0.10, 0.20):
                    offsets = (0.0, 0.0, 0.0) if design == "homog" else (-0.05, 0.0, 0.05)
                    sid = f"nc{n_c}_{design}_eff{eff:.2f}_shift{shift:+.2f}".replace("+", "p").replace("-", "m")
                    scenarios.append({
                        "scenario_id": sid, "seed": seed + len(scenarios), "reps": reps,
                        "n_treatment": 2 * n_c, "n_control": n_c, "p_treatment": round(P_C + eff, 4), "p_control": P_C,
                        "history_mode": history_mode,
                        "historical": [{"study_id": f"H{i+1}", "n": 100, "p": round(P_C + shift + o, 4),
                                        **({"x": round(100 * (P_C + shift + o))} if history_mode == "fixed" else {})} for i, o in enumerate(offsets)],
                        "design": {"history": design, "note": "hetero = study rates spread -0.05/0/+0.05 around the shifted rate"},
                        "configurations": CONFIGURATIONS,
                        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                                     "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}},
                        "execution": {"n_draws": 4000, "credible_level": 0.95}, "rule": {"threshold": 0.0, "probability": 0.975}})
    return scenarios


def write_refused(path: Path, rows: list) -> None:
    keys = ["history", "n_control", "experiment", "drift_sd", "effect_sd", "status", "reason"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore"); w.writeheader()
        w.writerows(rows)


def calibration_main(a) -> None:
    designs = [d for d in a.designs.split(",") if d]
    unknown = set(designs) - set(ts.DESIGNS)
    if unknown:
        raise SystemExit(f"unknown designs: {sorted(unknown)} (known: {', '.join(ts.DESIGNS)})")
    configs = [c for c in a.configs.split(",") if c] or None
    if configs:
        unknown_cfg = set(configs) - set(ts.configurations_by_id())
        if unknown_cfg:
            raise SystemExit(f"unknown configurations: {sorted(unknown_cfg)}")
    n_controls = tuple(int(x) for x in a.n_control.split(","))
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in designs}
    specs, refused, prefit = ts.screening_bundle(banks, a.k, a.experiment, n_controls, a.reps or 2000, configs)
    if a.limit:
        specs = specs[:a.limit]
    out = REPO_ROOT / a.out
    ts.write_bundle(out, specs)
    ts.write_bundle(out, prefit, "prefit_specs.jsonl")
    write_refused(out / "refused.csv", refused)
    shown = out.relative_to(REPO_ROOT) if out.is_relative_to(REPO_ROOT) else out
    skipped = sorted({r["history"] for r in refused})
    print(f"{len(specs)} screening specs in {shown}/specs.jsonl ({len(specs[0]['configurations']) if specs else 0} configurations, "
          f"reps {a.reps or 2000}, experiment {a.experiment}, designs {', '.join(designs)}, k = {a.k}, n_c {', '.join(map(str, n_controls))}); "
          f"{len(prefit)} MAP prefit specs; histories skipped (window unavailable): {', '.join(skipped) or 'none'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=None, help="replicates per scenario (default 1000; with --calibration 2000)")
    ap.add_argument("--out", default=None, help="default examples/oc_full/specs (with --calibration examples/oc_full/specs_track_s_binary)")
    ap.add_argument("--limit", type=int, default=0, help="write only the first N scenarios (smoke runs)")
    ap.add_argument("--seed", type=int, default=2026, help="per-scenario seeds are seed + index; keep small (simulate.R derives replicate seeds as seed*1000 + i); "
                    "not used with --calibration, whose seeds come from the screening stream of track_s_binary")
    ap.add_argument("--history-mode", choices=("fixed", "redraw"), default="fixed", help="fixed: counts x = round(n p) used as observed; redraw: redrawn from p in every replicate (grid_v1)")
    ap.add_argument("--calibration", action="store_true", help="the Track-S screening grid from the history bank (docstring)")
    ap.add_argument("--designs", default=",".join(ts.DESIGNS), help="--calibration: history designs")
    ap.add_argument("--k", type=int, default=ts.K_BANK, help="--calibration: the first k histories of each design")
    ap.add_argument("--experiment", choices=tuple(ts.EXPERIMENTS), default="conditional", help="--calibration: the drift anchor")
    ap.add_argument("--n-control", default=",".join(map(str, ts.N_CONTROL)), help="--calibration: current control sizes")
    ap.add_argument("--configs", default="", help="--calibration: comma-separated configuration ids (default: every ladder); keep no_borrow")
    a = ap.parse_args()
    if a.calibration:
        a.out = a.out or "examples/oc_full/specs_track_s_binary"
        return calibration_main(a)
    out = REPO_ROOT / (a.out or "examples/oc_full/specs"); out.mkdir(parents=True, exist_ok=True)
    scenarios = legacy_scenarios(a.reps or 1000, a.seed, a.history_mode)
    if a.limit:
        scenarios = scenarios[:a.limit]
    for sc in scenarios:
        (out / f"{sc['scenario_id']}.spec.json").write_text(json.dumps(sc, indent=1))
    (out / "index.txt").write_text("\n".join(sc["scenario_id"] for sc in scenarios) + "\n")
    print(f"{len(scenarios)} specs in {out.relative_to(REPO_ROOT) if out.is_relative_to(REPO_ROOT) else out} (reps {a.reps or 1000}, history {a.history_mode}); index.txt lists them in array order")


if __name__ == "__main__":
    main()
