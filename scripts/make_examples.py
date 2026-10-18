"""Write the example datasets used by tests, the dashboard and the kickoff slides."""
import json
from pathlib import Path

from dynborrow import EXAMPLES_DIR
from dynborrow.sim.scenarios import make_dataset

out = EXAMPLES_DIR / "datasets"
out.mkdir(parents=True, exist_ok=True)

# RBesT introduction vignette: ankylosing spondylitis placebo arms (RBesT::AS) with the vignette's new-trial data
AS = [(107, 23), (44, 12), (51, 19), (39, 9), (139, 39), (20, 6), (78, 9), (35, 10)]
rbest = {
    "schema_version": "0.1", "dataset_id": "rbest_as_placebo", "title": "RBesT vignette: ankylosing spondylitis placebo response (ASAS20 at week 6)",
    "endpoint": {"type": "binary", "name": "ASAS20 response", "definition": "ASAS20 response at week 6", "direction": "higher_is_better", "timepoint": "week 6"},
    "design": {"arms": 2, "randomized": True, "allocation_ratio": "4:1"},
    "current": {"treatment": {"n": 24, "x": 14}, "control": {"n": 6, "x": 1}},
    "historical": [{"study_id": f"Study {i+1}", "arm": "control", "n": n, "x": r, "source": "RBesT::AS (Baeten et al. 2013 and references therein)",
                    "endpoint_definition_matches": True} for i, (n, r) in enumerate(AS)],
    "participant_level": None,
    "provenance": {"source": "package_example", "created_at": "2026-10-17",
                   "reference": "RBesT introduction vignette (Weber et al. 2021, JSS 100(19)); r_placebo = 1 of 6, r_treat = 14 of 24",
                   "truth": None, "generator": None},
}
(out / "rbest_as_placebo.json").write_text(json.dumps(rbest, indent=1))

conc = make_dataset("synthetic_concordant_v1", seed=2026, p_treatment=0.45, p_control=0.30, n_treatment=60, n_control=30,
                    historical=[{"study_id": "H1", "n": 100, "p": 0.30}, {"study_id": "H2", "n": 80, "p": 0.30}, {"study_id": "H3", "n": 120, "p": 0.30}],
                    scenario="historical agreement; treatment effect +0.15", title="Synthetic: concordant historical controls")
conf = make_dataset("synthetic_conflict_v1", seed=2027, p_treatment=0.45, p_control=0.30, n_treatment=60, n_control=30,
                    historical=[{"study_id": "H1", "n": 100, "p": 0.50}, {"study_id": "H2", "n": 80, "p": 0.50}, {"study_id": "H3", "n": 120, "p": 0.50}],
                    scenario="historical controls 20 points higher (directional conflict); treatment effect +0.15", title="Synthetic: conflicting historical controls")
for d in (conc, conf):
    (out / f"{d['dataset_id']}.json").write_text(json.dumps(d, indent=1))
print("wrote", sorted(p.name for p in out.glob("*.json")))

# Participant-level scenarios for the PSCL covariate route (truth by quadrature; see dynborrow.sim.participants)
from dynborrow.sim.participants import PSCL_SCENARIOS, make_participant_dataset

pscl_titles = {
    "balanced": "Synthetic participant-level: external controls exchangeable with current controls",
    "imbalanced": "Synthetic participant-level: covariate imbalance (external shifted 0.5 SD), outcome model shared",
    "poor_overlap": "Synthetic participant-level: poor PS overlap (external shifted 1.5 SD, spread x0.6)",
    "imbalanced_drift": "Synthetic participant-level: covariate imbalance plus an outcome drift no covariate explains",
    "imbalanced_drift_neg": "Synthetic participant-level: covariate imbalance plus a negative outcome drift (external controls worse)",
}
for i, (name, sc) in enumerate(PSCL_SCENARIOS.items()):
    make_participant_dataset(f"synthetic_pscl_{name}_v1", seed=3001 + i, sc=sc, out_dir=out, scenario=name, title=pscl_titles[name])
print("wrote", sorted(p.name for p in out.glob("synthetic_pscl_*")))
