"""B2 runs/7: write the cells of the supplementary PSCL OC study (spec + replicates).

    cd codebase/methods/B2_pscl/runs/7 && PYTHONPATH=../../../../../src python3 gen.py [reps=1000]

Replicates are drawn by dynborrow.sim.participants, the platform's generator (as scripts/run_oc_pscl.py does), and the
specs follow scripts/run_oc_pscl.py. One cell, check_imbalanced_null, repeats an original cell of
examples/oc_demo_pscl with its seed (1110), to show that run_cell.R reproduces it.
"""
import json, sys
from dataclasses import replace
from pathlib import Path
import pandas as pd
from dynborrow.sim.participants import PSCL_SCENARIOS, CONTINUOUS_PSCL_SCENARIOS, ParticipantScenario, scenario_truth, simulate_participants

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
out = Path("cells"); out.mkdir(exist_ok=True)
base = dict(total_borrow=[0, 25, 50, 100], allocation="distance", n_strata=5, level=0.95, n_draws=4000, rule_probability=0.975)
cells = []   # (cell_id, group, scenario object, gamma name, spec overrides, seed)
three = ["balanced", "imbalanced", "imbalanced_drift_neg"]
eff = {"null": 0.0, "alt": 0.7}
cells.append(("check_imbalanced_null", "check", PSCL_SCENARIOS["imbalanced"], 0.0, {}, 1110))
idx = 0
def add(cid, group, sc, gamma, over):
    global idx
    cells.append((cid, group, sc, gamma, over, 1300 + idx)); idx += 1
for nc in (25, 100):
    for s in three:
        for e, g in eff.items():
            add(f"n{nc}_{s}_{e}", "sample_size", replace(PSCL_SCENARIOS[s], n_control=nc, n_treatment=2 * nc), g, {})
for k in (3, 10):
    for s in three:
        for e, g in eff.items():
            add(f"strata{k}_{s}_{e}", "n_strata", PSCL_SCENARIOS[s], g, {"n_strata": k})
for s in ["balanced", "imbalanced", "poor_overlap", "imbalanced_drift_neg"]:
    for e, g in eff.items():
        add(f"invdist_{s}_{e}", "allocation", PSCL_SCENARIOS[s], g, {"allocation": "inverse_distance"})
for e, g in eff.items():
    add(f"ps_omit_x3x4_imbalanced_{e}", "ps_misspecified", PSCL_SCENARIOS["imbalanced"], g, {"ps_covariates": ["x1", "x2"]})
    add(f"ps_nonlinear_imbalanced_scale_{e}", "ps_misspecified", ParticipantScenario(ext_shift=0.5, ext_scale=0.6), g, {})
for s in ["continuous_poor_overlap", "continuous_imbalanced"]:
    for e, g in {"null": 0.0, "alt": 3.0}.items():
        add(f"{s}_{e}", "continuous", CONTINUOUS_PSCL_SCENARIOS[s], g, {"outcome": "continuous"})
index = []
for cid, group, sc0, gamma, over, seed in cells:
    sc = replace(sc0, gamma=gamma); t = scenario_truth(sc)
    df = pd.concat([simulate_participants(sc, seed * 10_000 + r).assign(rep=r) for r in range(1, reps + 1)], ignore_index=True)
    df.to_csv(out / f"{cid}.reps.csv", index=False)
    truth = {k: v for k, v in t.items() if k in ("p_control", "p_treatment", "risk_difference", "mean_control", "mean_treatment", "mean_difference")}
    spec = {"cell_id": cid, "group": group, "gamma": gamma, "seed": seed, "reps": reps,
            "scenario_parameters": json.loads(json.dumps(sc, default=lambda o: o.__dict__)), "truth": truth, **base, **over}
    (out / f"{cid}.spec.json").write_text(json.dumps(spec, indent=1))
    index.append(cid); print("generated", cid, flush=True)
Path("cells/index.txt").write_text("\n".join(index) + "\n")
