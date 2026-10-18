"""PSCL operating characteristics (TASKS 3.5): the participant-level scenarios in PSCL_SCENARIOS x treatment effect {0, 0.7 logit} x
total_borrow {0, 25, 50, 100}, plus NO_BORROW / FULL_POOL anchors on the same replicates.

    .venv/bin/python scripts/run_oc_pscl.py [reps=500] [seed=11] [workers=4] [scenario,scenario,...]

Replicates are drawn by dynborrow.sim.participants (the only implementation of the data-generating process) and
written to runs/oc_pscl_tmp/; the R side (engines/exec/simulate_pscl.R) fits them in-process.
Results: examples/oc_demo_pscl/<cell>.oc.json; summarise with scripts/oc_pscl_figure.py.
"""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace

import pandas as pd

from dynborrow import ENGINES_DIR, REPO_ROOT
from dynborrow.sim.participants import PSCL_SCENARIOS, scenario_truth, simulate_participants

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 500
seed0 = int(sys.argv[2]) if len(sys.argv) > 2 else 11
workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
only = set(sys.argv[4].split(",")) if len(sys.argv) > 4 else None  # optional subset of scenario names
TOTAL_BORROW = [0, 25, 50, 100]
GAMMAS = {"null": 0.0, "alt": 0.7}

out_dir = REPO_ROOT / "examples" / "oc_demo_pscl"
tmp_dir = REPO_ROOT / "runs" / "oc_pscl_tmp"
out_dir.mkdir(parents=True, exist_ok=True)
tmp_dir.mkdir(parents=True, exist_ok=True)

cells = []
for j, (name, base) in enumerate(PSCL_SCENARIOS.items()):
    if only and name not in only:
        continue
    for k, (eff_name, gamma) in enumerate(GAMMAS.items()):
        sc = replace(base, gamma=gamma)
        cell_id = f"{name}_{eff_name}"
        seed = seed0 * 100 + 10 * j + k
        t = scenario_truth(sc)
        reps_df = pd.concat([simulate_participants(sc, seed * 10_000 + r).assign(rep=r) for r in range(1, reps + 1)], ignore_index=True)
        reps_path = tmp_dir / f"{cell_id}.reps.csv"
        reps_df.to_csv(reps_path, index=False)
        spec = {"cell_id": cell_id, "scenario": name, "gamma": gamma, "seed": seed, "reps": reps,
                "scenario_parameters": json.loads(json.dumps(sc, default=lambda o: o.__dict__)),
                "truth": {"p_control": t["p_control"], "p_treatment": t["p_treatment"], "risk_difference": t["risk_difference"],
                          "external_p_control": t["historical_p"][0], "estimand": t["estimand"]},
                "total_borrow": TOTAL_BORROW, "allocation": "distance", "n_strata": 5, "level": 0.95,
                "n_draws": 4000, "rule_probability": 0.975}
        spec_path = out_dir / f"{cell_id}.spec.json"
        spec_path.write_text(json.dumps(spec, indent=1))
        cells.append((cell_id, spec_path, reps_path))
        print("generated", cell_id, len(reps_df), "rows", flush=True)


def run(cell):
    cell_id, spec_path, reps_path = cell
    out = out_dir / f"{cell_id}.oc.json"
    p = subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "simulate_pscl.R"), "--spec", str(spec_path), "--reps", str(reps_path), "--out", str(out)],
                       cwd=str(ENGINES_DIR), capture_output=True, text=True, check=False)
    return cell_id, p.returncode, p.stdout + p.stderr[-1500:]


with ThreadPoolExecutor(max_workers=workers) as ex:
    for cell_id, code, log in ex.map(run, cells):
        print(f"== {cell_id} (exit {code})\n" + "\n".join(line for line in log.splitlines() if "built under" not in line and "out-of-sync" not in line), flush=True)
print("done")
