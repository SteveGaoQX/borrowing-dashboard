"""B2 runs/8: the two cells for the cjk coverage check (binary, imbalanced history, effect 0 and 0.7 on the logit
scale), drawn by dynborrow.sim.participants as runs/7 does.

    cd codebase/methods/B2_pscl/runs/8 && PYTHONPATH=../../../../../src python3 gen.py [reps=1000]
"""
import json, sys
from dataclasses import replace
from pathlib import Path
import pandas as pd
from dynborrow.sim.participants import PSCL_SCENARIOS, scenario_truth, simulate_participants

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
out = Path("cells"); out.mkdir(exist_ok=True)
for cid, gamma, seed in [("imbalanced_null", 0.0, 1801), ("imbalanced_alt", 0.7, 1802)]:
    sc = replace(PSCL_SCENARIOS["imbalanced"], gamma=gamma); t = scenario_truth(sc)
    df = pd.concat([simulate_participants(sc, seed * 10_000 + r).assign(rep=r) for r in range(1, reps + 1)], ignore_index=True)
    df.to_csv(out / f"{cid}.reps.csv", index=False)
    spec = {"cell_id": cid, "gamma": gamma, "seed": seed, "reps": reps, "truth": {k: t[k] for k in ("p_control", "p_treatment", "risk_difference")},
            "total_borrow": [0, 50], "allocation": "distance", "n_strata": 5, "level": 0.95}
    (out / f"{cid}.spec.json").write_text(json.dumps(spec, indent=1)); print("generated", cid, flush=True)
