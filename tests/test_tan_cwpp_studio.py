"""TAN_TWO_STEP and CWPP in the Studio: their results in the results table, the CSV export and the grid (an RMST
difference with a bootstrap SE and a labelled log HR, or a log HR only when the bootstrap gave no SE), a verdict when
either is the primary analysis under the RMST rule, and the run gate refusing what the engines refuse."""
import copy
import csv
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.app.views import quantity_keys, results_display, results_table
from dynborrow.engine.runner import ExecutionRefused, gate_plan, run_plan
from dynborrow.provenance import dataset_hash
from dynborrow.register import MethodRegister, cwpp_data_issues
from dynborrow.screening import comparison_plan, comparison_table
from dynborrow.survival import external_control_issues

DATASETS = EXAMPLES_DIR / "datasets"
REG = MethodRegister()
RULES = [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975},
         {"name": "hazard_reduction", "quantity": "log_hr", "direction": "less", "threshold": 0.0}]


def _ds(name: str = "synthetic_pskm_v1") -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _plan(ds: dict, configs: list, t_star=12, dataset_dir=DATASETS) -> dict:
    return {
        "schema_version": "0.1", "plan_id": "test-tan-cwpp",
        "request": {"text": "Tan and CWPP on the example", "received_at": "2026-12-20T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds, dataset_dir)},
        "estimand": {"quantities": ["rmst_difference", "log_hr"],
                     "treatment_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                     "control_vague_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001}, "clinical_margin": None, "t_star": t_star},
        "configurations": configs, "decision_rules": RULES,
        "execution": {"seed": 20261220, "n_draws": 20000, "credible_level": 0.95},
        "status": "confirmed", "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }


NB = {"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "No borrowing"}
TAN = {"config_id": "tan", "method_id": "TAN_TWO_STEP", "role": "primary", "params": {}, "label": "Tan two-step"}
CWPP = {"config_id": "cwpp", "method_id": "CWPP", "role": "comparator", "params": {"n_boot": 3}, "label": "CWPP"}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    ds = _ds()
    plan = _plan(ds, [NB, TAN, CWPP])
    rec = run_plan(plan, ds, REG, out_root=tmp_path_factory.mktemp("runs"), dataset_dir=DATASETS)
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    return ds, plan, rec.results


def test_tables_show_the_rmst_difference_and_a_labelled_log_hr(run):
    ds, plan, results = run
    t = results_table(results, "survival")
    by = t.set_index("config_id")
    assert by.loc["tan", "log HR label"] == "marginal" and by.loc["cwpp", "log HR label"] == "conditional"
    assert by.loc["no_borrow", "log HR point"] == "—" or by.loc["no_borrow", "log HR label"] in ("marginal", "")
    assert isinstance(by.loc["tan", "RMST diff point"], float) and isinstance(by.loc["cwpp", "RMST diff point"], float)
    g = results_display(results, "survival").set_index("configuration")
    assert g.loc["cwpp", "log HR"].endswith("conditional") and g.loc["tan", "log HR"].endswith("marginal")
    t.to_csv(index=False)                                              # the Studio CSV and the analysis package


def test_tables_take_a_log_hr_only_result_in_any_order(run):
    """A fit whose bootstrap gave no RMST SE reports the log HR only: no KeyError, a dash for the RMST difference,
    and the survival columns even when such a result comes first."""
    ds, plan, results = run
    only = copy.deepcopy([r for r in results if r["config_id"] in ("tan", "cwpp")])
    for r in only:
        del r["estimates"]["rmst_difference"]
    assert quantity_keys(only, None) == ("rmst_control", "rmst_difference")
    for batch in (only, [results[0]] + only):
        t = results_table(batch, "survival").set_index("config_id")
        assert t.loc["tan", "RMST diff point"] == "—" and isinstance(t.loc["tan", "log HR point"], float)
        g = results_display(batch, "survival").set_index("configuration")
        assert g.loc["cwpp", "RMST difference"] == "—" and g.loc["cwpp", "log HR"].endswith("conditional")


def test_a_tan_or_cwpp_primary_is_judged_under_the_rmst_rule(run):
    ds, plan, results = run
    rows = comparison_table(results, plan, ds, REG)
    v = {x["config_id"]: x for x in S.verdicts(rows, results, plan)}
    for cid in ("tan", "cwpp"):
        assert v[cid]["kind"] == "p_value" and v[cid]["meets"] is not None, v[cid]
        r = next(r for r in results if r["config_id"] == cid)
        d = next(d for d in r["frequentist_decisions"] if d["quantity"] == "rmst_difference")
        assert v[cid]["value"] == pytest.approx(d["p_value"])


def test_run_gate_refuses_interval_summaries_and_a_t_star_beyond_follow_up():
    old = _ds("synthetic_survival_v1")
    with pytest.raises(ExecutionRefused, match="tan: Tan two-step needs every external study as participant-level"):
        gate_plan(_plan(old, [NB, TAN]), old, REG, dataset_dir=DATASETS)
    ds = _ds()
    mf = min(float(ds["current"][a]["max_followup"]) for a in ("treatment", "control"))
    gate_plan(_plan(ds, [NB, TAN, CWPP], t_star=12), ds, REG, dataset_dir=DATASETS)
    for cfg, name in ((TAN, "Tan two-step"), (CWPP, "CWPP")):
        with pytest.raises(ExecutionRefused, match=rf"{cfg['config_id']}: {name}: t\* = {mf + 1:g} is beyond the follow-up"):
            gate_plan(_plan(ds, [NB, cfg], t_star=mf + 1), ds, REG, dataset_dir=DATASETS)


def test_events_and_censorings_the_fits_need(tmp_path):
    ds = _ds()
    assert external_control_issues("TAN_TWO_STEP", ds, {"t_star": 12}, DATASETS) == []
    assert external_control_issues("CWPP", ds, {"t_star": 12}, DATASETS) == []
    with open(DATASETS / ds["participant_level"]["path"], newline="") as fh:
        rows = list(csv.DictReader(fh))

    def write(rows, name):
        with open(tmp_path / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        d = copy.deepcopy(ds); d["participant_level"]["path"] = name
        return d

    treated = lambda r: r["source"] == "current" and r["arm"] == "treatment"
    d = write([dict(r, event="0") if treated(r) else r for r in rows], "no_treated_events.csv")
    # runs, with the engine's warning that the log HR is not estimable (Steve 2026-12-20: a corner case)
    assert external_control_issues("TAN_TWO_STEP", d, {"t_star": 12}, tmp_path) == []
    assert external_control_issues("CWPP", d, {"t_star": 12}, tmp_path) == []
    external = lambda r: r["source"] == "historical"
    d = write([dict(r, event="0") if external(r) else r for r in rows], "no_external_events.csv")
    assert external_control_issues("TAN_TWO_STEP", d, {"t_star": 12}, tmp_path) == []      # runs, with a warning
    control = lambda r: r["source"] == "current" and r["arm"] == "control"
    d = write([dict(r, event="0") if control(r) else r for r in rows], "no_control_events.csv")
    assert external_control_issues("TAN_TWO_STEP", d, {"t_star": 12}, tmp_path) == []
    assert external_control_issues("CWPP", d, {"t_star": 12}, tmp_path) == [
        "CWPP: the trial controls have no event: fit_adaptive_ph() cannot fit the trial's event model"]
    ext = [i for i, r in enumerate(rows) if r["source"] == "historical"]
    few = [dict(r, event="1") if i in ext[3:] else r for i, r in enumerate(rows)]           # three external censorings
    d = write(few, "few_censored.csv")
    assert external_control_issues("CWPP", d, {"t_star": 12}, tmp_path) == [
        "CWPP: fewer than 5 external controls are censored: the censoring model is not estimable (freq_ppp_repaired.R needs 5)"]
    # the summaries alone can say so (compare-all screening has no records)
    s = copy.deepcopy(ds); h = s["historical"][0]; h["interval_events"][-1] += h["n"] - sum(h["interval_events"]) - 3
    assert cwpp_data_issues(s) == ["CWPP needs at least 5 censored external controls for its censoring model; the external studies have 3"]
    assert not next(r for r in REG.compatibility(s) if r["method_id"] == "CWPP")["compatible"]


def test_cwpp_gate_checks_the_cut_points():
    ds = _ds()
    ok = external_control_issues("CWPP", ds, {"t_star": 12}, DATASETS, params={"cut_points": None})
    assert ok == []                                    # the default cut, the median external censoring time
    assert external_control_issues("CWPP", ds, {"t_star": 12}, DATASETS, params={"cut_points": [100]}) == [
        "CWPP: cut points must lie strictly between 0 and the longest follow-up (29.57)"]
    early = external_control_issues("CWPP", ds, {"t_star": 12}, DATASETS, params={"cut_points": [6]})
    assert len(early) == 1 and "no censoring from time 0 to 6" in early[0]
    # the run gate passes the configuration's parameters, sensitivity configurations included
    plan = _plan(ds, [NB, dict(CWPP, params={"cut_points": [6], "n_boot": 3})])
    with pytest.raises(ExecutionRefused, match="no censoring from time 0 to 6"):
        gate_plan(plan, ds, REG, dataset_dir=DATASETS)
    # a cut only the external follow-up reaches (external to 29.57, the trial to 29.44)
    late = external_control_issues("CWPP", ds, {"t_star": 12}, DATASETS, params={"cut_points": [29.5]})
    assert late == ["CWPP: cut points must lie before the end of the current trial's follow-up (29.44): the trial's event "
                    "model is fitted on the trial's records alone"]


def test_planning_checks_cwpp_cut_points_in_a_sensitivity_grid():
    from dynborrow.agent.tools import PlanningToolbox
    ds = _ds()
    plan = _plan(ds, [NB, CWPP])
    plan["sensitivity"] = [{"base_config_id": "cwpp", "param": "cut_points", "values": [[6]]}]
    tb = PlanningToolbox(ds, REG, dataset_dir=DATASETS)
    probs = tb.validate_plan(plan)["problems"]
    assert any(p.startswith("sensitivity on cwpp (cut_points = [6]): CWPP: the external controls have no censoring from time 0 to 6") for p in probs), probs


def test_tan_c_is_an_analyst_value_in_studio():
    ds = _ds()
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"tau": 12}})
    vals, src = S.initial_values(plan, ds)
    assert vals["TAN_TWO_STEP"] == {"c": None} and src["TAN_TWO_STEP"] == "unset"
    assert "8.25" in S.value_source_note("unset", "TAN_TWO_STEP", "survival")
    assert "exp(-c" in S.value_hint("TAN_TWO_STEP", "c", ds)
    assert S.check_value("TAN_TWO_STEP", "c", 3.0, REG, "survival", ds) is None
    assert S.check_value("TAN_TWO_STEP", "c", -1, REG, "survival", ds) is not None


def test_agent_prompts_follow_the_log_hr_label(run):
    from pathlib import Path

    from dynborrow.agent.explain import results_facts
    ds, plan, results = run
    d = Path(__file__).resolve().parents[1] / "src" / "dynborrow" / "agent" / "prompts"
    assert "survival.log_hr_label" in (d / "explanation_system.md").read_text()
    assert "conditional on the covariates" in (d / "planning_system.md").read_text()
    # the field the prompt names is the one the explanation tool gives
    labels = {c["config_id"]: c["survival"]["log_hr_label"] for c in results_facts(plan, results, ds)["configurations"]}
    assert labels["tan"] == "marginal" and labels["cwpp"] == "conditional"


def test_a_log_hr_marked_not_estimable_gets_no_verdict(run):
    ds, plan, results = run
    plan = copy.deepcopy(plan); plan["decision_rules"] = [dict(RULES[1], probability=0.975)]
    rule = plan["decision_rules"][0]
    res = copy.deepcopy(next(r for r in results if r["config_id"] == "tan"))
    assert S.frequentist_p(res, rule)[0] is not None
    res["estimates"]["log_hr"].update(estimable=False, not_estimable="the treated patients have no event")
    res["frequentist_decisions"] = [d for d in res["frequentist_decisions"] if d["quantity"] != "log_hr"]
    assert S.frequentist_p(res, rule) == (None, None)
    rows = comparison_table([res], plan, ds, REG)
    v = next(x for x in S.verdicts(rows, [res], plan) if x["config_id"] == "tan")
    assert v["value"] is None and v["meets"] is None
    assert v["how"].startswith("no conclusion") and "treated patients have no event" in v["how"]


@pytest.mark.parametrize("method_id", ["SREC", "TAN_TWO_STEP", "CWPP", "PSCL", "PSKM", "PS_PP", "PS_COMMENSURATE", "COMMENSURATE",
                                       "RMAP", "EB_RMAP", "SAM", "DISCOUNT_PRIOR", "TEST_THEN_POOL"])
def test_register_text_lists_are_plain_strings(method_id):
    # an unquoted "x: y" or comma inside a YAML flow list turns one sentence into a dict or several pieces (Codex review of PR 86)
    for key, value in REG.get(method_id).doc().items():
        if isinstance(value, list) and key not in ("engines", "references"):
            assert all(isinstance(x, str) for x in value), (method_id, key)
    assert len(REG.get(method_id).doc()["support_boundaries"]) == (2 if method_id == "CWPP" else 1)   # CWPP: survival, continuous
