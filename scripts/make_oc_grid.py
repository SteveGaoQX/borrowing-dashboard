"""Write the operating-characteristics grid as simulate.R spec files (task 3.4).

Grid (40 scenarios): effect {0, +0.15} x historical shift {-0.20, -0.10, 0, +0.10, +0.20} x history design
{3 studies of 100 at the same rate; 3 studies of 100 spread +-0.05 around the shifted rate} x current control size {30, 60}
(treatment arm twice the control arm). Every scenario runs the same 9 configurations: the two anchors, fixed power prior
a0 = 0.5, normalized power prior, SAM (delta 0.15), robust MAP (w = 0.2), test-then-pool (alpha 0.05), commensurate prior,
discount prior (Weibull).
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
           [--designs homog3,hetero3,single1] [--k 30] [--experiment conditional|repeated] [--n-control 20,50] [--configs ids]

--joint (2026-11-29, benchmark/param_sensitivity/JOINT_DESIGN.md): the joint tuning grid instead, on the screening seeds of
--calibration, where every scenario runs joint_configurations(design) (src/dynborrow/sim/track_s_binary.py):
each method's hyperparameters on a joint grid (power prior borrowed patients; NPP a0 prior mean x concentration; robust
MAP tau scale x robust weight; SAM delta x prior odds; discount prior alpha_max x Weibull scale x shape; commensurate T x
Gamma shape; test-then-pool alpha x test) with each zero-borrowing end, the no_borrow reference and the trial-only
threshold family. Designs default to the five common-rate designs (homog3, hetero3, single1, homog5, hetero5; n_c 20
and 50), or with --family rare to the six rare-event designs (single1r, homog3r, hetero3r at control rates 0.05 and 0.10;
n_c 50 and 100; drift on the log-odds scale), k to 2, reps to 500; --n-control overrides the family's sizes. Every
configuration is checked against the method register's parameter schema. Writes the same files as --calibration
(prefit_specs.jsonl: one spec per history with one RMAP configuration per tau scale) plus cost_estimate.csv: fits and
engine hours per method and n_c at the engine seconds per 1,000 fits of the 2026-11-01 pilot's cost ledger (its nearest
n_c for one it lacks).
For the common-rate family the drift is in percentage points of the control rate by default (--drift-scale pp: p_c =
anchor - d / 100 at d = 0, +-2.5, +-5, +-7.5, +-10, +-15, +-20, the null and the effect 0.4 SD at every drift, 26 cells per
history and n_c); --drift-scale sd keeps the SD_REF window (9 null drifts, the effect at drift 0). --methods pilot keeps the
pilot's methods (no borrowing with the threshold family, full pooling, power prior, NPP, robust MAP, SAM, test-then-pool);
--methods addon writes Steve's add-on points instead (SAM prior odds 0.5 and 0.75 at every delta of the grid, the power
prior at a0 = 0.2, 0.3, 0.5, and no_borrow) on exactly the same scenarios, seeds and replicates, so its results pair with
the pilot's replicate by replicate (joint_summarize.py reads both summaries together).
Usage: python scripts/make_oc_grid.py --joint [--family common|rare] [--drift-scale pp|sd|logodds] [--methods all|pilot|ids]
           [--reps 500] [--out examples/oc_full/specs_track_s_binary_joint] [--designs homog3,hetero3,single1,homog5,hetero5] [--k 2]
           [--experiment conditional|repeated] [--n-control 20,50] [--configs ids]"""
import argparse, csv, json, subprocess
from pathlib import Path
from dynborrow import REPO_ROOT
from dynborrow.sim import track_s_binary as ts

calibration_configurations = ts.calibration_configurations   # the Track-S ladders (mirrors make_oc_grid_continuous.py)

CONFIGURATIONS = [
    {"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}},
    {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}},
    {"config_id": "pp_a0_0.5", "method_id": "PP_FIXED", "params": {"a0": 0.5, "engine": "analytic"}},   # the grid's engine (default now hdbayes)
    {"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "grid_size": 1001, "engine": "quadrature"}},   # the grid's engine (binary default now hdbayes)
    {"config_id": "sam_d0.15", "method_id": "SAM", "params": {"delta": 0.15, "informative_prior": "pooled_beta"}},
    {"config_id": "rmap_w0.2", "method_id": "RMAP", "params": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}, "robust_weight": 0.2, "n_components": 3,   # 3: the engine default before RMAP 1.4
                                                              "mcmc": {"chains": 2, "iter": 2000, "warmup": 500}}},
    {"config_id": "ttp_a0.05", "method_id": "TEST_THEN_POOL", "params": {"alpha_test": 0.05, "test": "chisq"}},
    {"config_id": "commensurate", "method_id": "COMMENSURATE", "params": {"tau_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                                                                         "mcmc": {"chains": 2, "iter": 1500, "warmup": 500, "adapt_delta": 0.95},
                                                                         "engine": "rstan"}},   # the grid's engine, written out (default now psborrow2)
    {"config_id": "discount_weibull", "method_id": "DISCOUNT_PRIOR", "params": {"discount_function": "weibull", "alpha_max": 1}},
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


def write_refused(path: Path, rows: list, keys=("history", "n_control", "experiment", "drift_sd", "effect_sd", "status", "reason")) -> None:
    keys = list(keys)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore"); w.writeheader()
        w.writerows(rows)


def _designs(a, default) -> list:
    designs = [d for d in (a.designs or ",".join(default)).split(",") if d]
    unknown = set(designs) - set(ts.DESIGNS)
    if unknown:
        raise SystemExit(f"unknown designs: {sorted(unknown)} (known: {', '.join(ts.DESIGNS)})")
    return designs


def calibration_main(a) -> None:
    designs = _designs(a, ts.CALIBRATION_DESIGNS)
    rare = [d for d in designs if ts.family_of(d) != "common"]
    if rare:
        raise SystemExit(f"--calibration runs the one-parameter ladders, set in the common-rate family's units: not for {', '.join(rare)} (use --joint)")
    configs = [c for c in a.configs.split(",") if c] or None
    if configs:
        unknown_cfg = set(configs) - set(ts.configurations_by_id())
        if unknown_cfg:
            raise SystemExit(f"unknown configurations: {sorted(unknown_cfg)}")
    n_controls = tuple(int(x) for x in a.n_control.split(",")) if a.n_control else ts.N_CONTROL
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in designs}
    a.k = ts.K_BANK if a.k is None else a.k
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


def joint_main(a) -> None:
    """The joint tuning grid (docstring): every joint configuration of each design, validated against the register."""
    from dynborrow.register import MethodRegister
    designs = _designs(a, ts.RARE_DESIGNS if a.family == "rare" else ts.JOINT_DESIGNS)
    families = {ts.family_of(d) for d in designs}
    scale = a.drift_scale or ("logodds" if families == {"rare"} else "pp")
    if len(families) > 1:
        raise SystemExit("one bundle per design family: the common-rate and rare-event families drift on different scales")
    if (scale == "logodds") != (families == {"rare"}):
        raise SystemExit(f"--drift-scale {scale} does not fit the {families.pop()} family: the common-rate family drifts in percentage "
                         "points (pp) or SD_REF units (sd), the rare-event family on the log-odds scale (logodds)")
    addon = a.methods == "addon"   # Steve's add-on points: the pilot's scenarios and seeds, other settings
    try:
        methods = None if addon else ts.joint_methods(a.methods)
    except ValueError as e:
        raise SystemExit(str(e)) from e
    pool = ts.joint_addon_configurations if addon else (lambda d: ts.joint_configurations(d, methods))
    configs = [c for c in a.configs.split(",") if c] or None
    if configs:
        unknown_cfg = set(configs) - set(ts.joint_addon_config_ids() if addon else ts.joint_config_ids())
        if unknown_cfg:
            raise SystemExit(f"unknown {'add-on' if addon else 'joint'} configurations: {sorted(unknown_cfg)}")
    reg = MethodRegister()
    for d in designs:   # every setting must be a valid plan parameter set of its method
        for c in pool(d):
            reg.validate_params(c["method_id"], c["params"])
    n_controls = tuple(int(x) for x in a.n_control.split(",")) if a.n_control else None   # None: each design family's sizes
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in designs}
    k, reps = (2 if a.k is None else a.k), (a.reps or 500)
    config_set = "addon" if addon else "joint"
    if scale == "pp":
        specs, refused, prefit = ts.joint_pp_screening_bundle(banks, k, a.experiment, n_controls, reps, configs, methods, config_set=config_set)
    else:
        keep = None if methods is None else {c["config_id"] for d in designs for c in ts.joint_configurations(d, methods)}
        ids = keep if configs is None else (set(configs) if keep is None else set(configs) & keep)
        specs, refused, prefit = ts.joint_screening_bundle(banks, k, a.experiment, n_controls, reps, ids, config_set)
    if a.limit:
        specs = specs[:a.limit]
    engine = engine_commit(a.engine_commit)
    for s in specs + prefit:   # the engines the bundle is meant to run on; collect_oc.py checks the run against it
        s["design"]["engine_commit"] = engine
    out = REPO_ROOT / a.out
    ts.write_bundle(out, specs)
    ts.write_bundle(out, prefit, "prefit_specs.jsonl")
    write_refused(out / "refused.csv", refused, ("history", "n_control", "experiment", "drift_pp", "drift_sd", "effect_sd", "status", "reason")
                  if scale == "pp" else ("history", "n_control", "experiment", "drift_sd", "effect_sd", "status", "reason"))
    with open(REPO_ROOT / ts.COST_LEDGER, newline="") as fh:
        cost = ts.engine_cost_estimate(specs, list(csv.DictReader(fh)))
    with open(out / "cost_estimate.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cost[0]) if cost else ["method"]); w.writeheader(); w.writerows(cost)
    shown = out.relative_to(REPO_ROOT) if out.is_relative_to(REPO_ROOT) else out
    skipped = sorted({r["history"] for r in refused})
    fits = sum(r["fits"] for r in cost); hours = sum(r["engine_hours"] or 0 for r in cost)
    meta = {"engine_commit": engine, "written_by_commit": git_head(), "config_set": config_set, "methods": a.methods or "all",
            "experiment": a.experiment, "drift_scale": scale, "designs": designs, "k": k, "reps": reps, "seed_stream": "screen",
            "specs": len(specs), "prefit_specs": len(prefit), "configurations": sorted({c["config_id"] for s in specs for c in s["configurations"]}),
            "fits": fits, "engine_hours_estimate": round(hours, 2), "cost_basis": f"{ts.COST_LEDGER} (the pilot's seconds per 1,000 fits)"}
    (out / "bundle_meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    n_cfg = sorted({len(s["configurations"]) for s in specs})
    ncs = sorted({s["n_control"] for s in specs})
    cells = "the null and the effect at every drift" if scale == "pp" else "the null at every drift, the effect at drift 0"
    print(f"{len(specs)} joint screening specs in {shown}/specs.jsonl ({'/'.join(map(str, n_cfg)) or 0} configurations, reps {reps}, "
          f"experiment {a.experiment}, drift scale {scale} ({cells}), methods {a.methods or 'all'}, designs {', '.join(designs)}, k = {k}, "
          f"n_c {', '.join(map(str, ncs))}); "
          f"{len(prefit)} MAP prefit specs ({sum(len(p['configurations']) for p in prefit)} MAP priors); "
          f"histories skipped (window unavailable): {', '.join(skipped) or 'none'}; for the engines at {engine} ({shown}/bundle_meta.json)")
    by_m: dict = {}
    for r in cost:
        e = by_m.setdefault(r["method"], [0, 0.0]); e[0] += r["fits"]; e[1] += r["engine_hours"] or 0
    print(f"{fits:,} fits; estimated engine time {hours:,.1f} h at the pilot's seconds per 1,000 fits ({ts.COST_LEDGER}): "
          + ", ".join(f"{m} {f:,} fits {h:,.1f} h" for m, (f, h) in sorted(by_m.items(), key=lambda kv: -kv[1][1]))
          + f"; per method and n_c in {shown}/cost_estimate.csv")


def git_head() -> str | None:
    try:
        return subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "--short=8", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip() or None
    except (OSError, subprocess.CalledProcessError):
        return None


def engine_commit(given: str | None) -> str:
    """The engine commit a joint bundle is for: --engine-commit (an add-on that pairs with a run on older engines: the
    pilot's 711db47), else this checkout's HEAD."""
    c = (given or "").strip() or git_head()
    if not c:
        raise SystemExit("no git checkout here: pass --engine-commit, the commit of the engines the bundle will run on")
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=None, help="replicates per scenario (default 1000; with --calibration 2000, with --joint 500)")
    ap.add_argument("--out", default=None, help="default examples/oc_full/specs (with --calibration examples/oc_full/specs_track_s_binary, "
                    "with --joint examples/oc_full/specs_track_s_binary_joint)")
    ap.add_argument("--limit", type=int, default=0, help="write only the first N scenarios (smoke runs)")
    ap.add_argument("--seed", type=int, default=2026, help="per-scenario seeds are seed + index; keep small (simulate.R derives replicate seeds as seed*1000 + i); "
                    "not used with --calibration, whose seeds come from the screening stream of track_s_binary")
    ap.add_argument("--history-mode", choices=("fixed", "redraw"), default="fixed", help="fixed: counts x = round(n p) used as observed; redraw: redrawn from p in every replicate (grid_v1)")
    ap.add_argument("--calibration", action="store_true", help="the Track-S screening grid from the history bank (docstring)")
    ap.add_argument("--joint", action="store_true", help="the joint tuning grid from the history bank (docstring)")
    ap.add_argument("--designs", default=None, help="--calibration / --joint: history designs (default: homog3,hetero3,single1 / "
                    "the five common-rate designs)")
    ap.add_argument("--k", type=int, default=None, help=f"--calibration / --joint: the first k histories of each design (default {ts.K_BANK} / 2)")
    ap.add_argument("--experiment", choices=tuple(ts.EXPERIMENTS), default="conditional", help="--calibration / --joint: the drift anchor")
    ap.add_argument("--n-control", default=None, help="--calibration / --joint: current control sizes (default 20,50; --joint: the design "
                    "family's, 20,50 common and 50,100 rare)")
    ap.add_argument("--family", choices=("common", "rare"), default="common", help="--joint: the default designs (common-rate or rare-event family)")
    ap.add_argument("--drift-scale", choices=("pp", "sd", "logodds"), default=None, help="--joint: percentage points of the control rate (pp, "
                    "the common family's default: the null and the effect at every drift of JOINT_PP_DRIFTS), SD_REF units (sd: the window "
                    "drifts, the effect at drift 0), or the rare family's log-odds scale (logodds, its default)")
    ap.add_argument("--methods", default="all", help="--joint: 'all', 'pilot' (no borrowing with the threshold family, full pooling, power "
                    "prior, NPP, robust MAP, SAM, test-then-pool), 'addon' (Steve's points the pilot lacks, on the pilot's scenarios and "
                    "seeds: SAM prior odds 0.5 and 0.75 at every delta, the power prior at a0 = 0.2, 0.3, 0.5, and no_borrow) or "
                    "comma-separated method ids")
    ap.add_argument("--engine-commit", default=None, help="--joint: the engine commit the bundle is meant to run on, recorded in "
                    "bundle_meta.json and every spec (default: this checkout's HEAD; the add-on pairs with the pilot, so 711db47)")
    ap.add_argument("--configs", default="", help="--calibration / --joint: comma-separated configuration ids (default: every one); keep no_borrow")
    a = ap.parse_args()
    if a.calibration and a.joint:
        raise SystemExit("--calibration and --joint are two different grids: choose one")
    if a.calibration:
        a.out = a.out or "examples/oc_full/specs_track_s_binary"
        return calibration_main(a)
    if a.joint:
        a.out = a.out or "examples/oc_full/specs_track_s_binary_joint"
        return joint_main(a)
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
