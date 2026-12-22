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

# Demonstration examples: four data sets that each show one thing on the results page (threshold 0.975). Each is one
# draw, chosen among the seeds whose decisions show the scenario's point as the one with counts closest to their
# expected values (for demo 4 also with the adjusted control estimates close to the true control rate); a demo shows a
# pattern, not how often it occurs. tests/test_demo_examples.py runs the engines and checks each point.
#   demo 1  borrowing helps: external controls agree, the effect is real, the current control arm is small
#   demo 2  external controls worse and no true effect: full pooling rejects (a false positive); NPP (computed from the
#           summaries, one a0 common to the three studies), robust MAP, SAM and test-then-pool do not
HIST3 = [{"study_id": "H1", "n": 100}, {"study_id": "H2", "n": 80}, {"study_id": "H3", "n": 120}]
demo1 = make_dataset("demo1_borrowing_helps", seed=3804, p_treatment=0.50, p_control=0.30, n_treatment=60, n_control=30,
                     historical=[dict(h, p=0.30) for h in HIST3],
                     scenario="historical agreement; treatment effect +0.20; small current control arm", title="Demo 1: borrowing helps")
demo2 = make_dataset("demo2_external_worse", seed=3260, p_treatment=0.45, p_control=0.45, n_treatment=100, n_control=50,
                     historical=[dict(h, p=0.25) for h in HIST3],
                     scenario="no treatment effect; historical controls 20 points lower: pooling inflates the effect", title="Demo 2: external controls worse")
for d in (demo1, demo2):
    (out / f"{d['dataset_id']}.json").write_text(json.dumps(d, indent=1))

# Participant-level scenarios for the PSCL covariate route (truth by quadrature; see dynborrow.sim.participants)
from dynborrow.sim.participants import DEMO_SCENARIOS, PSCL_SCENARIOS, make_participant_dataset

#   demo 3  external controls better than any covariate explains, real effect: full pooling and NPP adjust for the
#           covariates and still reject, but their effect shrinks; SAM, PS-SAM and test-then-pool stay out and keep it
#           (PSCL borrows its fixed amount and its effect shrinks)
#   demo 4  the external controls differ only through their covariates: the methods that adjust for them (no borrowing,
#           full pooling, NPP, PSCL, PS-SAM) reject; SAM and test-then-pool read the raw gap as a conflict and do not.
#           PSCL's strata leave one covariate over the 0.1 balance limit, so the results page puts a caveat on it
make_participant_dataset("demo3_external_better", seed=1312, sc=DEMO_SCENARIOS["external_better"], out_dir=out, scenario="external_better",
                         title="Demo 3: external controls better")
make_participant_dataset("demo4_covariates_explain", seed=887, sc=DEMO_SCENARIOS["covariates_explain"], out_dir=out, scenario="covariates_explain",
                         title="Demo 4: covariates explain the gap")
print("wrote", sorted(p.name for p in out.glob("demo*")))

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

# Continuous endpoint (docs/design/CONTINUOUS_ENDPOINT.md). RBesT normal-endpoint article: Crohn's disease placebo arms
# (RBesT::crohn, change from baseline in CDAI) with the article's known sampling SD 88, and the article's trial data
# (active -29.2, se 14.0, n 39; placebo -63.1, se 13.9, n 20), stored as arm sd = se * sqrt(n).
import math

CROHN = [("Gastr06", 74, -51), ("AIMed07", 166, -49), ("NEJM07", 328, -36), ("Gastr01a", 20, -47), ("APhTh04", 25, -90), ("Gastr01b", 58, -54)]
crohn = {
    "schema_version": "0.1", "dataset_id": "rbest_crohn", "title": "RBesT article: Crohn's disease placebo (CDAI change from baseline)",
    "endpoint": {"type": "continuous", "name": "CDAI change from baseline",
                 "definition": "change from baseline in the Crohn's Disease Activity Index (negative = improvement)", "direction": "lower_is_better"},
    "design": {"arms": 2, "randomized": True},
    "current": {"treatment": {"n": 39, "mean": -29.2, "sd": 14.0 * math.sqrt(39)}, "control": {"n": 20, "mean": -63.1, "sd": 13.9 * math.sqrt(20)}},
    "historical": [{"study_id": s, "arm": "control", "n": n, "mean": y, "sd": 88, "source": "RBesT::crohn (Hueber et al. 2012 and references therein); sd 88 assumed known as in the RBesT article",
                    "endpoint_definition_matches": True} for s, n, y in CROHN],
    "participant_level": None,
    "provenance": {"source": "package_example", "created_at": "2026-10-26",
                   "reference": "RBesT normal-endpoint article (vignettes/articles/introduction_normal.Rmd): sigma = 88; trial active -29.2 (se 14.0, n 39), placebo -63.1 (se 13.9, n 20); arm sd = se * sqrt(n)",
                   "truth": None, "generator": None},
}
(out / "rbest_crohn.json").write_text(json.dumps(crohn, indent=1))

from dynborrow.sim.participants import CONTINUOUS_PSCL_SCENARIOS

make_participant_dataset("synthetic_pscl_continuous_imbalanced_v1", seed=3101, sc=CONTINUOUS_PSCL_SCENARIOS["continuous_imbalanced"], out_dir=out,
                         scenario="continuous_imbalanced",
                         title="Synthetic participant-level (continuous): covariate imbalance (external shifted 0.5 SD), outcome model shared")
print("wrote rbest_crohn.json, synthetic_pscl_continuous_imbalanced_v1")

# Survival endpoint (docs/design/SURVIVAL_ENDPOINT.md): piecewise-exponential truth on the dataset's time breaks, proportional
# hazards (HR 0.7) in the current trial, three historical control studies (one as participant-level records, two as
# published per-interval events and exposure), staggered entry and administrative censoring; t* = the default rule.
import numpy as np
import pandas as pd

from dynborrow.survival import arm_summary, default_t_star, interval_summary, pwe_rmst, pwe_sample, pwe_survival

rng = np.random.default_rng(4142)
BREAKS = [0, 3, 6, 9, 12, 18, 24]
HAZ = [0.040, 0.050, 0.045, 0.040, 0.035, 0.030]   # control hazard per month in each interval
HR = 0.70
HIST = [("H1", 150, 1.00, "participant_level"), ("H2", 200, 1.10, "interval_summary"), ("H3", 120, 0.90, "interval_summary")]


def followup(n, analysis_month, accrual, dropout=0.01):
    """Staggered entry over `accrual` months, analysis at `analysis_month`, exponential dropout."""
    admin = analysis_month - rng.uniform(0, accrual, n)
    return np.minimum(admin, rng.exponential(1 / dropout, n))


rows = []
def add(source, arm, study, n, hazards, analysis_month, accrual):
    t_ev = pwe_sample(rng, n, hazards, BREAKS); c = followup(n, analysis_month, accrual)
    t = np.round(np.minimum(t_ev, c), 4); e = (t_ev <= c).astype(int)
    for ti, ei in zip(t, e):
        rows.append({"id": f"{study}-{arm}-{len(rows) + 1}", "source": source, "arm": arm, "study": study, "time": float(ti), "event": int(ei)})
    return t, e

cur_t = add("current", "treatment", "current", 120, [h * HR for h in HAZ], 22, 10)
cur_c = add("current", "control", "current", 60, HAZ, 22, 10)
hist = []
for sid, n, f, fmt in HIST:
    t_ev = pwe_sample(rng, n, [h * f for h in HAZ], BREAKS); c = followup(n, 36, 12)
    t = np.round(np.minimum(t_ev, c), 4); e = (t_ev <= c).astype(int)
    r, E = interval_summary(t, e, BREAKS)
    if fmt == "participant_level":
        for ti, ei in zip(t, e):
            rows.append({"id": f"{sid}-control-{len(rows) + 1}", "source": "historical", "arm": "control", "study": sid, "time": float(ti), "event": int(ei)})
    hist.append({"study_id": sid, "arm": "control", "format": fmt, "n": n, "interval_events": r, "interval_exposure": [round(x, 10) for x in E],
                 "source": "synthetic (generator in scripts/make_examples.py)", "endpoint_definition_matches": True})
surv = {
    "schema_version": "0.1", "dataset_id": "synthetic_survival_v1",
    "title": "Synthetic survival: piecewise-exponential control hazards, HR 0.7, three historical controls (one participant-level, two interval summaries)",
    "endpoint": {"type": "survival", "name": "overall survival", "definition": "time from randomisation to death (synthetic)",
                 "direction": "higher_is_better", "time_unit": "months", "time_breaks": BREAKS},
    "design": {"arms": 2, "randomized": True, "allocation_ratio": "2:1"},
    "current": {"treatment": arm_summary(*cur_t, BREAKS), "control": arm_summary(*cur_c, BREAKS)},
    "historical": hist,
    "participant_level": {"path": "synthetic_survival_v1.participants.csv", "format": "csv",
                          "columns": {"id": "id", "source": "source", "arm": "arm", "time": "time", "event": "event", "study": "study"}},
    "provenance": {"source": "synthetic", "created_at": "2026-10-27", "notes": "seed 4142; entry uniform over 10 months, analysis at month 22, dropout 0.01 / month (historical: 12 and 36)", "generator": None},
}
ts, _ = default_t_star(surv)
lam_t = [h * HR for h in HAZ]
surv["provenance"]["truth"] = {
    "t_star": ts, "rmst_control": pwe_rmst(ts, HAZ, BREAKS), "rmst_treatment": pwe_rmst(ts, lam_t, BREAKS),
    "rmst_difference": pwe_rmst(ts, lam_t, BREAKS) - pwe_rmst(ts, HAZ, BREAKS),
    "survival_control": pwe_survival(ts, HAZ, BREAKS), "survival_treatment": pwe_survival(ts, lam_t, BREAKS), "log_hr": float(np.log(HR)),
    "hazard_control": HAZ, "historical_hazard_ratio": [f for _, _, f, _ in HIST],
    "estimand": "RMST and survival at the default t* of this dataset; proportional hazards, no covariates (marginal = conditional log HR)",
    "method": "closed form for piecewise-constant hazards", "scenario": "historical hazards x 1.0 / 1.1 / 0.9 of the current control"}
pd.DataFrame(rows).to_csv(out / "synthetic_survival_v1.participants.csv", index=False)
(out / "synthetic_survival_v1.json").write_text(json.dumps(surv, indent=1))
print("wrote synthetic_survival_v1 (t* =", round(ts, 3), ")")
