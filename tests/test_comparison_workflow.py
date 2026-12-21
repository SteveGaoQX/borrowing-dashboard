"""Compare-all mode of the LangGraph workflow: screen -> review -> execute -> compare -> explain."""
import json
from unittest.mock import Mock

import pytest
from langgraph.types import Command

from dynborrow import EXAMPLES_DIR
from dynborrow.agent import workflow
from dynborrow.agent.adapters import AdapterResult
from dynborrow.engine.runner import RunRecord

SAVED = EXAMPLES_DIR / "runs" / "synthetic_concordant_v1"
NOT_SAVED = ["DISCOUNT_PRIOR", "TEST_THEN_POOL", "COMMENSURATE", "EB_RMAP"]   # the saved example run has no results for these


class FakeAdapter:
    """Scripted model: it only ever explains (compare-all mode never drafts)."""
    provider = "fake"
    model = "test"

    def __init__(self):
        self.contexts = []

    def generate(self, instructions, context, output_schema):
        history = context["messages"]
        self.contexts.append(json.loads(next(m["content"] for m in history if m["role"] == "human")))
        text = "Without borrowing the control rate is {{configurations/no_borrow/estimates/p_control/point}}."
        data = {"content": "", "tool_calls": [{"name": "submit_explanation", "arguments_json": json.dumps({"text": text})}]}
        return AdapterResult(self.provider, status="ok", data=data)


@pytest.fixture
def execute(monkeypatch):
    def run(plan, dataset, **kwargs):
        results = []
        for c in plan["configurations"]:
            f = SAVED / f"{c['config_id']}.result.json"
            results.append(json.loads(f.read_text()) if f.exists() else
                           {"config_id": c["config_id"], "method_id": c["method_id"], "status": "failed", "error": "no saved result"})
        return RunRecord("test-run", plan["plan_id"], workflow.plan_hash(plan), plan["dataset_ref"]["data_hash"], "now",
                         results=results)
    mock = Mock(side_effect=run)
    monkeypatch.setattr(workflow, "run_plan", mock)
    return mock


def start(dataset, adapter, options=None, **kwargs):
    graph = workflow.build_comparison_workflow(adapter, dataset, **kwargs)
    config = {"configurable": {"thread_id": "compare"}}
    state = graph.invoke(workflow.comparison_start(options), config)
    return graph, config, state


def review_of(graph, config):
    return graph.get_state(config).interrupts[0].value


def approve(graph, config, **overrides):
    return graph.invoke(Command(resume={"approved": True, "confirmed_by": "tester",
                                        "plan_hash": review_of(graph, config)["plan_hash"], **overrides}), config)


def test_screen_reaches_review_without_a_model_call(dataset, execute):
    adapter = FakeAdapter()
    graph, config, state = start(dataset, adapter)
    assert state["status"] == "needs_review" and state["plan"]["status"] == "draft"
    assert adapter.contexts == [] and state.get("trace", []) == []
    review = review_of(graph, config)
    assert review["kind"] == "confirmation"
    assert review["screening"]["covariates"]["verdict"] == "no_covariates"
    available = {m["method_id"] for m in review["screening"]["methods"] if m["available"]}
    assert {c["method_id"] for c in review["plan"]["configurations"]} == available
    assert review["plan"]["review_questions"]          # the example values the analyst should confirm
    execute.assert_not_called()


def test_complete_chain_builds_the_table_and_explains_it(dataset, execute):
    adapter = FakeAdapter()
    graph, config, _ = start(dataset, adapter, {"exclude": NOT_SAVED})
    state = approve(graph, config)
    assert state["status"] == "complete", state.get("error")
    plan = execute.call_args.args[0]
    assert plan["status"] == "confirmed" and plan["confirmation"]["plan_hash"] == state["approved_hash"]
    assert [r["config_id"] for r in state["comparison"]] == [c["config_id"] for c in plan["configurations"]]
    assert all(r["status"] == "ok" for r in state["comparison"])
    assert state["explanation"]["check"]["verified"]
    assert [t["stage"] for t in state["trace"]] == ["explain"]
    context = adapter.contexts[-1]
    assert context["covariate_assessment"]["verdict"] == "no_covariates"
    assert context["covariate_aware_methods_available"] == []      # aggregate data: no participant-level records
    assert graph.invoke(None, config)["status"] == "complete"
    execute.assert_called_once()


def test_screen_options_at_review_rescreen_and_need_a_new_confirmation(dataset, execute):
    graph, config, _ = start(dataset, FakeAdapter())
    first = review_of(graph, config)
    state = graph.invoke(Command(resume={"screen_options": {"exclude": NOT_SAVED, "overrides": {"PP_FIXED": {"a0": 0.5}}}}), config)
    assert state["status"] == "needs_review"
    second = review_of(graph, config)
    assert second["plan_hash"] != first["plan_hash"]
    assert not {c["method_id"] for c in second["plan"]["configurations"]} & set(NOT_SAVED)
    stale = graph.invoke(Command(resume={"approved": True, "confirmed_by": "tester", "plan_hash": first["plan_hash"]}), config)
    assert stale["status"] == "failed"
    execute.assert_not_called()


def test_partial_engine_failure_keeps_the_others(dataset, execute):
    graph, config, _ = start(dataset, FakeAdapter())
    state = approve(graph, config)
    rows = {r["method_id"]: r for r in state["comparison"]}
    assert all(rows[m]["status"] == "failed" for m in NOT_SAVED if m in rows)
    assert rows["NO_BORROW"]["status"] == "ok" and "failed" in state["warning"]
    assert state["status"] == "complete"


def test_without_a_model_the_run_ends_at_the_table(dataset, execute):
    graph, config, _ = start(dataset, None, {"exclude": NOT_SAVED})
    state = approve(graph, config)
    assert state["status"] == "complete" and state.get("explanation") is None and state["comparison"]
    execute.assert_called_once()


def test_without_a_model_a_text_correction_is_refused(dataset, execute):
    graph, config, _ = start(dataset, None)
    state = graph.invoke(Command(resume={"correction": "use a0 = 0.3"}), config)
    assert state["status"] == "failed" and "screen_options" in state["error"]
    execute.assert_not_called()


def test_rejection_never_executes(dataset, execute):
    graph, config, _ = start(dataset, FakeAdapter())
    assert graph.invoke(Command(resume={"approved": False}), config)["status"] == "cancelled"
    execute.assert_not_called()


def test_live_engines_on_the_imbalanced_example(tmp_path):
    """Real R engines (no model): every available method except COMMENSURATE (psborrow2) runs, and the two PS methods
    move the control estimate towards the current-trial truth (0.391), which the aggregate-data methods cannot do here
    because the external controls' raw rate (0.44) equals the current controls'. FULL_POOL runs its closed form (the
    aggregate-data reference; on hdbayes it fits the covariates too); PP_FIXED and NPP run hdbayes where CmdStan is
    installed, their reference engines elsewhere."""
    from conftest import cmdstan_available
    p = EXAMPLES_DIR / "datasets" / "synthetic_pscl_imbalanced_v1.json"
    ds = json.loads(p.read_text())
    overrides = {"FULL_POOL": {"engine": "analytic"}} | ({} if cmdstan_available() else
                                                         {"PP_FIXED": {"engine": "analytic"}, "NPP": {"engine": "quadrature"}, "NO_BORROW": {"engine": "analytic"}})
    opts = {"exclude": ["COMMENSURATE", "PS_COMMENSURATE"], "overrides": overrides}
    graph, config, state = start(ds, None, opts, dataset_dir=p.parent, out_root=tmp_path, workers=4)
    assert review_of(graph, config)["screening"]["covariates"]["verdict"] == "substantial"
    state = approve(graph, config)
    assert state["status"] == "complete", state.get("error")
    rows = {r["method_id"]: r for r in state["comparison"]}
    # methods fitted through hdbayes (CmdStan) fail with this message where CmdStan is missing, as on GitHub's CI
    no_stan = {m for m, r in rows.items() if "CmdStan was not found" in (r.get("error") or "")}
    assert no_stan <= {"RMAP", "LEAP"}, no_stan
    assert all(r["status"] == "ok" for m, r in rows.items() if m not in no_stan), {m: r["error"] for m, r in rows.items() if r["status"] != "ok"}
    truth = ds["provenance"]["truth"]["p_control"]
    full_pool = abs(rows["FULL_POOL"]["control"]["point"] - truth)
    for m in ("PSCL", "PS_SAM"):
        assert abs(rows[m]["control"]["point"] - truth) < full_pool


def test_the_grids_option_reaches_the_plan_the_engines_and_the_table(dataset, execute):
    """Parameter grids (2026-11-18): screen_options["grids"] adds sensitivity grids; the table has a row per executed configuration."""
    from dynborrow.engine.runner import expand_configurations
    graph, config, _ = start(dataset, FakeAdapter(), {"exclude": NOT_SAVED, "grids": True})
    review = review_of(graph, config)
    grids = {g["base_config_id"]: g["values"] for g in review["plan"]["sensitivity"]}
    assert grids == {"pp_fixed": [0.25, 0.75], "rmap": [0.1, 0.5], "sam": [0.075, 0.225]}
    state = approve(graph, config)
    assert state["status"] == "complete", state.get("error")
    plan = execute.call_args.args[0]
    assert plan["sensitivity"] == review["plan"]["sensitivity"] and plan["confirmation"]["plan_hash"] == state["approved_hash"]
    table = state["comparison"]
    assert len(table) == len(expand_configurations(plan)) == 12
    assert [r["config_id"] for r in table][:5] == ["no_borrow", "full_pool", "pp_fixed__a0_0p25", "pp_fixed", "pp_fixed__a0_0p75"]
    assert {r["config_id"] for r in table if r["base_config_id"]} == {"pp_fixed__a0_0p25", "pp_fixed__a0_0p75", "rmap__robust_weight_0p1",
                                                                   "rmap__robust_weight_0p5", "sam__delta_0p075", "sam__delta_0p225"}
    # without the option nothing changes: one configuration per method, no grid
    graph2 = workflow.build_comparison_workflow(FakeAdapter(), dataset)
    config2 = {"configurable": {"thread_id": "no-grid"}}
    graph2.invoke(workflow.comparison_start({"exclude": NOT_SAVED}), config2)
    assert graph2.get_state(config2).interrupts[0].value["plan"]["sensitivity"] == []
