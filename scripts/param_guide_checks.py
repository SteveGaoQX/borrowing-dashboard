"""Engine runs behind the parameter guide (methods.yaml param_guide, docs/design/PARAMETER_GUIDE.md): one parameter varied
at a time, each on a dataset where the external controls agree with the current ones and on one where they do not.

Usage:  python scripts/param_guide_checks.py --out <dir> [--set binary|covariate|survival ...]
  binary     PP_FIXED, NPP, RMAP, SAM, DISCOUNT_PRIOR, TEST_THEN_POOL on synthetic_concordant_v1 / synthetic_conflict_v1
  covariate  PSCL, PS_SAM on synthetic_pscl_balanced_v1 / synthetic_pscl_imbalanced_drift_neg_v1 (needs psrwe)
  survival   SURV_EXNEX on synthetic_survival_v1 (needs JAGS)
Prints one line per run (borrowed fraction on the common ELIR scale, the method's own weight, the control estimate) and
writes <dir>/param_guide_checks.json. Nothing in the repository is written. One run is refused by its engine on purpose:
PS_SAM with trim [0.3, 0.7] on the balanced example keeps no external control (the guide says such a range is refused)."""
from __future__ import annotations

import argparse
import datetime as dt
import json
from pathlib import Path

from dynborrow import EXAMPLES_DIR
from dynborrow.compare import comparison_summary
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.provenance import plan_hash
from dynborrow.register import MethodRegister

beta = lambda a, b: {"dist": "beta", "a": a, "b": b}
half = lambda s: {"dist": "HalfNormal", "scale": s}
SETS = {
    "binary": (["synthetic_concordant_v1", "synthetic_conflict_v1"], [
        ("PP_FIXED", "a0", [0.25, 0.5, 0.75], {}),
        ("NPP", "a0_prior", [beta(1, 5), beta(1, 1), beta(5, 1)], {}),
        ("RMAP", "robust_weight", [0.1, 0.2, 0.5], {}),
        ("RMAP", "tau_prior", [half(0.25), half(0.5), half(1.0)], {}),
        ("RMAP", "beta_prior_sd", [1, 2, 4], {}),
        ("SAM", "delta", [0.075, 0.15, 0.225], {}),
        ("SAM", "prior_odds", [0.1, 1, 10], {"delta": 0.15}),
        ("SAM", "informative_prior", ["pooled_beta", "map"], {"delta": 0.15}),
        ("DISCOUNT_PRIOR", "weibull_scale", [0.07, 0.135, 0.27], {}),
        ("DISCOUNT_PRIOR", "weibull_shape", [1.5, 3, 6], {}),
        ("DISCOUNT_PRIOR", "alpha_max", [0.5, 1], {}),
        ("TEST_THEN_POOL", "alpha_test", [0.01, 0.05, 0.3], {}),
    ]),
    "covariate": (["synthetic_pscl_balanced_v1", "synthetic_pscl_imbalanced_drift_neg_v1"], [
        ("PSCL", "total_borrow", [20, 40, 60], {}),
        ("PS_SAM", "delta", [0.075, 0.15, 0.225], {}),
        ("PS_SAM", "prior_odds", [0.1, 1, 10], {"delta": 0.15}),
        ("PS_SAM", "trim", [[0.3, 0.7], [0.1, 0.9], [0.0, 1.0]], {"delta": 0.15}),
    ]),
    "survival": (["synthetic_survival_v1"], [
        ("SURV_EXNEX", "ex_probability", [0.2, 0.5, 0.8, 1.0], {}),
        ("SURV_EXNEX", "nex_sd", [0.5, 1, 2], {}),
    ]),
}


def show(v) -> str:
    if isinstance(v, dict):
        return ",".join(f"{k}={x}" for k, x in v.items() if k != "dist")
    return str(v)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--set", nargs="*", default=["binary"], choices=sorted(SETS))
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    reg, d, rows = MethodRegister(), EXAMPLES_DIR / "datasets", []
    for name in args.set:
        datasets, grid = SETS[name]
        for ds_name in datasets:
            ds = json.loads((d / f"{ds_name}.json").read_text())
            plan = example_plan(ds, include_sensitivity=False, dataset_dir=d)
            cfgs, meta = [c for c in plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL")], {}
            for mid, param, values, fixed in grid:
                for i, v in enumerate(values):
                    cid = f"{mid.lower()}__{param}_{i}"
                    cfgs.append({"config_id": cid, "method_id": mid, "role": "comparator", "params": {**fixed, param: v}, "label": cid,
                                 "rationale": "parameter guide check"})
                    meta[cid] = (mid, param, v)
            plan["configurations"], plan["status"] = cfgs, "confirmed"
            plan["confirmation"] = {"confirmed_by": "param_guide_checks.py", "confirmed_at": dt.datetime.now().isoformat(timespec="seconds"),
                                    "plan_hash": plan_hash(plan)}
            rec = run_plan(plan, ds, reg, out_root=args.out, workers=args.workers, dataset_dir=d)
            ctrl = {"binary": "p_control", "continuous": "mean_control", "survival": "rmst_control"}[ds["endpoint"]["type"]]
            for r in rec.results:
                if r["config_id"] not in meta:
                    continue
                mid, param, v = meta[r["config_id"]]
                row = {"dataset": ds_name, "method": mid, "param": param, "value": v, "status": r["status"]}
                if r["status"] == "ok":
                    cs, w, est = comparison_summary(r), (r.get("borrowing") or {}).get("weight") or {}, r["estimates"][ctrl]
                    row.update(weight=w.get("value"), weight_definition=w.get("definition"), borrowed_fraction=cs.get("borrowed_fraction"),
                               prior_ess_elir=cs.get("prior_ess_elir"), borrowed_events=cs.get("borrowed_events"),
                               control=est.get("mean", est.get("estimate")))
                else:
                    row["error"] = (r.get("error") or "")[:300]
                rows.append(row)
    (args.out / "param_guide_checks.json").write_text(json.dumps(rows, indent=1))
    f = lambda x: "   —  " if x is None else f"{x:6.3f}"
    for r in rows:
        head = f"{r['dataset']:40s} {r['method']:15s} {r['param']:17s} {show(r['value']):14s}"
        print(head + (f" borrowed {f(r['borrowed_fraction'])}  weight {f(r['weight'])} ({r['weight_definition']})  control {f(r['control'])}"
                      if r["status"] == "ok" else f" FAILED {r['error'][:120]}"))
    failed = [r for r in rows if r["status"] != "ok"]
    print(f"{len(rows) - len(failed)} of {len(rows)} runs ok" + ("" if not failed else "; not ok: " + ", ".join(
        f"{r['method']} {r['param']} = {show(r['value'])} on {r['dataset']}" for r in failed)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
