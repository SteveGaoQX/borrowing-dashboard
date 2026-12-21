"""SREC (srEC, review row B10) outside the R engine: what the register, the example plans and the run gate accept
(register.srec_data_issues, the same rules as srec_records() in engines/R/34_engine_srec.R), the per-endpoint parameter
schema, and the CSV results table for a method that reports no control estimate."""
import copy
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import views
from dynborrow.engine.runner import ExecutionRefused, gate_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, srec_data_issues
from dynborrow.schemas import SchemaError
from dynborrow.survival import arm_summary

R = MethodRegister()
DATASETS = EXAMPLES_DIR / "datasets"


def _load(name):
    return json.loads((DATASETS / f"{name}.json").read_text())


def _surv_with_covariates(covariates=("x1", "x2")):
    """synthetic_survival_v1 with covariate columns declared and only its participant-level external study kept."""
    ds = _load("synthetic_survival_v1")
    ds["participant_level"]["columns"]["covariates"] = list(covariates)
    ds["historical"] = [h for h in ds["historical"] if h.get("format") == "participant_level"]
    return ds


def _compatible(ds):
    return next(r for r in R.compatibility(ds) if r["method_id"] == "SREC")


def test_continuous_rules():
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    assert srec_data_issues(ds) == [] and _compatible(ds)["compatible"]
    assert "SREC" in [c["method_id"] for c in example_plan(ds, dataset_dir=DATASETS)["configurations"]]
    for col in ("outcome", "study", "arm", "id", "source"):          # the outcome or a design column as a covariate
        bad = copy.deepcopy(ds); bad["participant_level"]["columns"]["covariates"] = ["x1", col]
        assert any(f"covariate {col} is also a record column" in x for x in srec_data_issues(bad)), col
        assert not _compatible(bad)["compatible"]
    two = copy.deepcopy(ds); two["historical"] = two["historical"] * 2
    assert any("exactly one external study (the dataset has 2)" in x for x in srec_data_issues(two))
    assert "SREC" not in [c["method_id"] for c in example_plan(two, dataset_dir=DATASETS)["configurations"]]
    none = copy.deepcopy(ds); none["participant_level"]["columns"]["covariates"] = []
    assert any("at least one covariate" in x for x in srec_data_issues(none))


def test_survival_rules():
    ds = _load("synthetic_survival_v1")           # no covariates; two of its three external studies are interval summaries
    issues = srec_data_issues(ds)
    assert any("at least one covariate" in x for x in issues) and any("interval summaries only: H2, H3" in x for x in issues)
    assert not _compatible(ds)["compatible"]
    assert "SREC" not in [c["method_id"] for c in example_plan(ds, dataset_dir=DATASETS)["configurations"]]
    assert srec_data_issues(_surv_with_covariates()) == []
    assert any("at least two covariates" in x for x in srec_data_issues(_surv_with_covariates(["x1"])))
    assert any("covariate time is also a record column" in x for x in srec_data_issues(_surv_with_covariates(["x1", "time"])))
    mixed = _load("synthetic_survival_v1"); mixed["participant_level"]["columns"]["covariates"] = ["x1", "x2"]
    assert srec_data_issues(mixed) == ["srEC needs every external study as participant-level records with covariates; "
                                       "interval summaries only: H2, H3"]


def test_run_gate_refuses_what_the_engine_cannot_run():
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    ds["participant_level"]["columns"]["covariates"] = ["x1", "outcome"]     # the outcome listed as a covariate
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    assert "SREC" not in [c["method_id"] for c in plan["configurations"]]
    plan["configurations"].append({"config_id": "srec", "method_id": "SREC", "role": "comparator", "params": {},
                                   "label": "srEC", "rationale": "added by hand"})
    # the dataset check at the gate refuses it for every method that reads the records (participant_level_issues)
    with pytest.raises(SchemaError, match="participant_level: covariate outcome is also a record column"):
        gate_plan(plan, ds, R, dataset_dir=DATASETS)


def test_run_gate_keeps_t_star_within_the_current_trials_follow_up(tmp_path):
    """As PSKM's tau: t* at most the earlier of the last time break and the shorter arm's follow-up."""
    import csv
    import random
    ds = _surv_with_covariates()
    with open(DATASETS / ds["participant_level"]["path"], newline="") as fh:
        rows = list(csv.DictReader(fh))
    rnd = random.Random(1)
    for r in rows:
        r["x1"], r["x2"] = f"{rnd.gauss(0, 1):.4f}", str(rnd.randint(0, 1))

    def write(rows, name):
        with open(tmp_path / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        d = copy.deepcopy(ds); d["participant_level"]["path"] = name
        for arm in ("treatment", "control"):                          # the aggregate view agrees with the records
            mine = [r for r in rows if r["source"] == "current" and r["arm"] == arm]
            d["current"][arm] = arm_summary([float(r["time"]) for r in mine], [int(r["event"]) for r in mine],
                                            d["endpoint"]["time_breaks"])
        return d

    d = write(rows, "surv.csv")
    plan = example_plan(d, status="confirmed", dataset_dir=tmp_path)
    assert "SREC" in [c["method_id"] for c in plan["configurations"]]
    plan["estimand"]["t_star"] = 18
    gate_plan(plan, d, R, dataset_dir=tmp_path)                        # within both arms' follow-up (about 22)
    short = [dict(r, time=str(min(float(r["time"]), 15.0)), event="0" if float(r["time"]) > 15 else r["event"])
             if r["source"] == "current" and r["arm"] == "treatment" else r for r in rows]   # treated followed to 15
    d = write(short, "short.csv")
    plan = example_plan(d, status="confirmed", dataset_dir=tmp_path); plan["estimand"]["t_star"] = 18
    with pytest.raises(ExecutionRefused, match=r"srEC: t\* = 18 is beyond 15, the earlier of the last time break"):
        gate_plan(plan, d, R, dataset_dir=tmp_path)
    # the first grid point t*/n_grid before the earliest follow-up time in the records (0.0707): what engine_srec()
    # refuses, here before any fit, sensitivity values included
    d = write(rows, "surv.csv")
    plan = example_plan(d, status="confirmed", dataset_dir=tmp_path); plan["estimand"]["t_star"] = 0.5
    srec = next(c for c in plan["configurations"] if c["method_id"] == "SREC")
    srec["params"] = dict(srec.get("params") or {}, n_grid=5)                     # 0.1: after the earliest time
    gate_plan(plan, d, R, dataset_dir=tmp_path)
    plan["sensitivity"] = [{"base_config_id": srec["config_id"], "param": "n_grid", "values": [5, 10]}]
    with pytest.raises(ExecutionRefused, match=srec["config_id"] + r"__n_grid_10: srEC: the first time-grid point "
                       r"t\*/n_grid = 0.05 is before the earliest follow-up time in the data \(0.0707\)"):
        gate_plan(plan, d, R, dataset_dir=tmp_path)


def test_parameters_by_endpoint():
    assert R.validate_params("SREC", {}, "continuous") == {"se_method": "eq4", "n_boot": 100}
    assert R.validate_params("SREC", {}, "survival") == {"n_boot": 50, "n_grid": 10}
    with pytest.raises(Exception, match="se_method"):
        R.validate_params("SREC", {"se_method": "eq4"}, "survival")      # survival's SE is always the bootstrap
    with pytest.raises(Exception, match="n_grid"):
        R.validate_params("SREC", {"n_grid": 5}, "continuous")


def _summary(est, lo, hi, kind):
    s = {"interval": {"type": kind, "level": 0.95, "lower": lo, "upper": hi}}
    s.update({"mean": est} if "credible" in kind else {"estimate": est, "se": 0.1})
    return s


def _result(cid, mid, ctrl_kind, with_control=True):
    est = {"mean_difference": _summary(1.0, 0.5, 1.5, ctrl_kind)}
    if with_control:
        est["mean_control"] = _summary(20.0, 19.0, 21.0, ctrl_kind)
    return {"config_id": cid, "method_id": mid, "status": "ok", "engine": {"name": "x"}, "estimates": est, "borrowing": {}}


def test_csv_keeps_each_rows_interval_type_and_leaves_a_missing_control_blank():
    res = [_result("no_borrow", "NO_BORROW", "equal_tailed_credible"), _result("pscl", "PSCL", "wald_confidence"),
           _result("srec", "SREC", "wald_confidence", with_control=False)]
    tab = views.results_table(res, "continuous").set_index("config_id")
    cred, wald = "mean_control 95% equal_tailed_credible", "mean_control 95% wald_confidence"
    assert tab.loc["no_borrow", cred] == "[19, 21]" and tab.loc["pscl", wald] == "[19, 21]"
    assert tab[cred].isna()["pscl"] and tab[wald].isna()["no_borrow"]          # not relabelled with another row's type
    assert tab.loc["srec", "mean_control point"] == "—" and tab.loc["srec", [cred, wald]].isna().all()


def test_balance_and_overlap_checks_name_srec_as_regression_adjustment():
    """SREC's label is 'regression-adjusted (AIPW)': the balance/overlap checks name it as not covered, as ADJ_REG."""
    from dynborrow.app import studio_results as SR
    row = {"config_id": "srec", "method_id": "SREC", "label": "srEC", "uses_covariates": True, "status": "ok"}
    res = {"config_id": "srec", "method_id": "SREC", "status": "ok", "estimates": {}, "borrowing": {}}
    st = {c["key"]: c for c in SR.run_checks(None, None, [row], [res], R)["checks"]}
    for key in ("balance", "overlap"):
        assert "Regression adjustment (srEC) is not covered by the balance and overlap checks." in st[key]["line"], st[key]["line"]


def _surv_records(tmp_path):
    """_surv_with_covariates() with covariate values in its records (earliest follow-up 0.0707) and matching arm summaries."""
    import csv
    import random
    ds = _surv_with_covariates()
    with open(DATASETS / ds["participant_level"]["path"], newline="") as fh:
        rows = list(csv.DictReader(fh))
    rnd = random.Random(1)
    for r in rows:
        r["x1"], r["x2"] = f"{rnd.gauss(0, 1):.4f}", str(rnd.randint(0, 1))
    with open(tmp_path / "surv.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    ds["participant_level"]["path"] = "surv.csv"
    for arm in ("treatment", "control"):
        mine = [r for r in rows if r["source"] == "current" and r["arm"] == arm]
        ds["current"][arm] = arm_summary([float(r["time"]) for r in mine], [int(r["event"]) for r in mine], ds["endpoint"]["time_breaks"])
    return ds


def test_planning_checks_and_screening_leave_out_the_srec_grid_the_engine_refuses(tmp_path):
    """The run gate's srEC time-grid check (survival.srec_survival_issues) also runs in the planning tools' validate_plan,
    on sensitivity values too, and in compare-all screening, so a draft that cannot run is not confirmed first."""
    from dynborrow.agent.tools import PlanningToolbox
    from dynborrow.screening import comparison_plan
    d = _surv_records(tmp_path)
    box = PlanningToolbox(d, R, dataset_dir=tmp_path)
    plan = example_plan(d, dataset_dir=tmp_path); plan["estimand"]["t_star"] = 0.5
    srec = next(c for c in plan["configurations"] if c["method_id"] == "SREC")
    srec["params"] = {"n_grid": 10}                                               # 0.05: before the earliest time
    first = "srEC: the first time-grid point t*/n_grid = 0.05 is before the earliest follow-up time in the data (0.0707)"
    assert any(p.startswith(f"{srec['config_id']}: {first}") for p in box.validate_plan(plan)["problems"])
    srec["params"] = {"n_grid": 5}
    assert not [p for p in box.validate_plan(plan)["problems"] if "srEC" in p]
    plan["sensitivity"] = [{"base_config_id": srec["config_id"], "param": "n_grid", "values": [10]}]
    assert any(p.startswith(f"sensitivity on {srec['config_id']}: {first}") for p in box.validate_plan(plan)["problems"])
    # compare-all: PSKM's tau 0.5 becomes every method's t*, and srEC at n_grid 10 is left out with the reason
    cp = comparison_plan(d, R, tmp_path, overrides={"PSKM": {"tau": 0.5}, "SREC": {"n_grid": 10}})
    assert cp["estimand"]["t_star"] == 0.5
    assert "SREC" not in [c["method_id"] for c in cp["configurations"]]
    assert any(q.startswith("SREC is available but not included: ") and first in q for q in cp["review_questions"])
    cp = comparison_plan(d, R, tmp_path, overrides={"PSKM": {"tau": 0.5}, "SREC": {"n_grid": 5}})
    assert "SREC" in [c["method_id"] for c in cp["configurations"]]


def test_srec_grid_check_in_units_of_t_star():
    """engine_srec() divides the times and the grid by t* and puts a time within 1e-9 of a grid point on it: an earliest
    time 1.3 with t* = 3.9 and n_grid = 3 is on the first grid point although 1.3 / 3.9 > 1 / 3 in floating point."""
    from dynborrow.survival import srec_survival_issues
    ds = _surv_with_covariates()
    assert 1.3 / 3.9 > 1 / 3
    assert srec_survival_issues(ds, {"t_star": 3.9}, {"n_grid": 3}, cache={"time": 1.3}) == []
    assert srec_survival_issues(ds, {"t_star": 3.9}, {"n_grid": 3}, cache={"time": 1.31})


def test_screening_checks_srec_after_pskm(tmp_path):
    """compare-all checks srEC last, at the final t*: a PSKM tau the gates refuse leaves PSKM out and the plan at the default
    t*, where srEC runs, so srEC stays in."""
    from dynborrow.screening import comparison_plan
    d = _surv_records(tmp_path)
    cp = comparison_plan(d, R, tmp_path, overrides={"PSKM": {"tau": 100}})
    ids = [c["method_id"] for c in cp["configurations"]]
    assert "PSKM" not in ids and "SREC" in ids
    assert cp["estimand"].get("t_star") is None
    assert not [q for q in cp["review_questions"] if q.startswith("SREC is available but not included")]


def test_srec_grid_check_matches_the_engine_at_the_tolerance():
    """The planning check repeats engine_srec()'s snapping step by step: 0.250000001 with t* = 1 and n_grid = 4 is not within
    1e-9 of 0.25 in floating point, so the engine refuses it, and so does the check."""
    from dynborrow.survival import srec_grid_refuses
    assert abs(0.250000001 - 0.25) > 1e-9
    assert srec_grid_refuses(0.250000001, 4)
    assert not srec_grid_refuses(0.25 + 5e-10, 4) and not srec_grid_refuses(0.1, 4)
    assert not srec_grid_refuses(1.3 / 3.9, 3)


def test_compare_all_reads_the_records_once_for_the_srec_check(tmp_path, monkeypatch):
    """comparison_plan() validates every candidate and sensitivity value; the earliest follow-up time for the srEC check is
    read from the participant records once per toolbox, not once per call."""
    import inspect

    from dynborrow import schemas
    from dynborrow.screening import comparison_plan
    real, reads = schemas.read_participant_level, []

    def counting(*a, **k):
        if any(f.function == "srec_survival_issues" for f in inspect.stack()):
            reads.append(1)
        return real(*a, **k)
    monkeypatch.setattr(schemas, "read_participant_level", counting)
    d = _surv_records(tmp_path)
    cp = comparison_plan(d, R, tmp_path)
    assert "SREC" in [c["method_id"] for c in cp["configurations"]]
    assert len(reads) == 1
