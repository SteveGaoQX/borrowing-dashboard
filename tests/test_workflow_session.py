"""Session lifecycle checks used by the dashboard (no provider or R calls)."""
import copy
import json
import threading

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent import workflow
from dynborrow.agent.adapters import AdapterResult
from dynborrow.agent.orchestrator import WorkflowSession
from dynborrow.engine.runner import RunRecord, expand_configurations
from dynborrow.plans import example_plan
from dynborrow.provenance import plan_hash


class Adapter:
    provider = "codex"
    model = None

    def __init__(self, plan):
        self.plan = plan
        self.calls = []
        self.explain_started = threading.Event()
        self.release = threading.Event()
        self.release.set()
        self.fail_explanation = False

    def generate(self, instructions, context, output_schema):
        self.calls.append(context)
        names = {t["function"]["name"] for t in context["tools"]}
        if "submit_plan" in names:
            return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
                {"name": "submit_plan", "arguments_json": json.dumps({"plan": self.plan})}]})
        self.explain_started.set()
        assert self.release.wait(5), "test did not release explanation"
        if self.fail_explanation:
            return AdapterResult(self.provider, error="provider unavailable")
        return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
            {"name": "submit_explanation", "arguments_json": json.dumps({"text":
             "NO_BORROW control estimate: {{configurations/no_borrow/estimates/p_control/point}}."})}]})


@pytest.fixture
def session(dataset, tmp_path, monkeypatch):
    adapter = Adapter(workflow.example_template(dataset))
    s = WorkflowSession(dataset, adapter, out_root=tmp_path)
    s.engine_calls = []

    def execute(plan, dataset, **kwargs):
        s.engine_calls.append(copy.deepcopy(plan))
        configs = expand_configurations(plan)
        results = [json.loads((EXAMPLES_DIR / "runs" / "synthetic_concordant_v1" /
                              f"{c['config_id']}.result.json").read_text()) for c in configs]
        for c in configs:
            kwargs["on_status"](c["config_id"], "DONE")
        calls = [dict(c, params=s.register.validate_params(c["method_id"], c["params"], "binary"))
                 for c in configs]
        return RunRecord("session-test", plan["plan_id"], plan_hash(plan),
                         plan["dataset_ref"]["data_hash"], "now", results=results, executed_calls=calls)

    monkeypatch.setattr(workflow, "run_plan", execute)
    return s


def test_dashboard_chain_and_duplicate_confirmation(session):
    assert session.draft("Compare the three methods").accepted
    assert not session.engine_calls
    session.confirm_and_run("Test analyst")
    assert session.state["status"] == "complete"
    assert session.explanation.verified
    assert session.exec_state["status"] == "done"
    assert session.correspondence()["mismatches"] == []
    with pytest.raises(RuntimeError, match="already run"):
        session.confirm_and_run("Test analyst")
    assert len(session.engine_calls) == 1
    assert (session.out_root / session.record.run_id / "workflow.json").exists()


def test_results_are_available_while_explanation_runs_and_actions_are_locked(session):
    session.draft("Compare methods")
    session.adapter.release.clear()
    worker = session.confirm_and_run("Test analyst", background=True)
    try:
        assert session.adapter.explain_started.wait(5)
        assert session.record and session.exec_state["status"] == "done"
        assert session.explain_state["status"] == "running" and session.busy
        with pytest.raises(RuntimeError, match="already running"):
            session.confirm_and_run("Test analyst")
        with pytest.raises(RuntimeError, match="already running"):
            session.revise("Change the discount")
    finally:
        session.adapter.release.set()
        worker.join(5)
    assert not session.busy and session.explanation.verified
    assert len(session.engine_calls) == 1


def test_example_plan_uses_same_review_without_model_drafting(session):
    assert session.load_plan(session.adapter.plan).accepted
    assert not session.adapter.calls
    session.confirm_and_run("Test analyst")
    assert session.explanation.verified and len(session.adapter.calls) == 1


def test_failed_explanation_retry_preserves_engine_run(session):
    session.draft("Compare methods")
    session.adapter.fail_explanation = True
    session.confirm_and_run("Test analyst")
    assert session.exec_state["status"] == "done"
    assert session.explain_state["status"] == "failed"
    session.adapter.fail_explanation = False
    session.explain()
    assert session.explanation.verified and session.error is None
    assert len(session.engine_calls) == 1


def test_revision_clears_results_and_needs_new_confirmation(session):
    session.draft("Compare methods")
    session.confirm_and_run("Test analyst")
    assert session.revise("Keep the same methods").accepted
    assert session.record is None and session.explanation is None
    assert session.plan["status"] == "draft"
    assert len(session.engine_calls) == 1


@pytest.mark.parametrize("change", ["name", "plan", "missing"])
def test_invalid_confirmation_keeps_review_pending(session, change):
    session.draft("Compare methods")
    if change == "plan":
        session.plan["execution"]["seed"] += 1
    if change == "missing":
        session.plan["missing_specifications"] = [{"field": "a0", "question": "Which discount?"}]
    with pytest.raises(ValueError):
        session.confirm_and_run("" if change == "name" else "Test analyst")
    assert not session.engine_calls


@pytest.mark.parametrize("filename", ["rbest_crohn.json", "synthetic_survival_v1.json"])
def test_general_workflow_preserves_other_endpoints_and_catalogue(filename, tmp_path):
    path = EXAMPLES_DIR / "datasets" / filename
    dataset = json.loads(path.read_text())
    plan = example_plan(dataset, dataset_dir=path.parent)
    adapter = Adapter(plan)
    s = WorkflowSession(dataset, adapter, dataset_dir=path.parent, out_root=tmp_path)
    assert s.draft("Use the supplied example specifications").accepted
    assert s.plan["configurations"] == plan["configurations"]
    assert s.plan["sensitivity"] == plan["sensitivity"]
    # The agent can choose its own method reads; all registry tools remain available.
    names = {t["function"]["name"] for t in adapter.calls[0]["tools"]}
    assert {"list_methods", "get_method_doc", "submit_plan"} <= names


def test_saved_run_can_be_explained_without_execution(session):
    session.draft("Compare methods")
    session.confirm_and_run("Test analyst")
    plan, record = copy.deepcopy(session.plan), copy.deepcopy(session.record)
    session.load_run(plan, record)
    assert session.explain().verified
    assert len(session.engine_calls) == 1
    record.plan_hash = "incorrect"
    with pytest.raises(ValueError, match="does not match"):
        session.load_run(plan, record)


def test_partial_run_is_explained_and_can_be_explained_again(session, monkeypatch):
    real = workflow.run_plan

    def partly(plan, dataset, **kwargs):
        record = real(plan, dataset, **kwargs)
        last = record.results[-1]   # a failed result as the runner writes it: ids kept, no estimates
        record.results[-1] = {"config_id": last["config_id"], "method_id": last["method_id"], "status": "failed",
                              "error": "remote execution failed: job timed out"}
        return record

    monkeypatch.setattr(workflow, "run_plan", partly)
    session.draft("Compare methods")
    session.confirm_and_run("Test analyst")
    assert session.exec_state["status"] == "done" and session.error is None
    assert session.explanation.verified and "configurations failed" in session.warning
    session.explain()                                           # Regenerate explanation accepts the partial run
    assert session.explanation.verified and len(session.engine_calls) == 1


def test_failed_revision_keeps_the_plan_confirmable(session):
    session.draft("Compare methods")
    reviewed = plan_hash(session.plan)
    session.adapter.plan = None                                  # the redraft submits nothing usable
    original = session.adapter.generate

    def failing(instructions, context, output_schema):
        if "submit_plan" in {t["function"]["name"] for t in context["tools"]}:
            return AdapterResult(session.adapter.provider, error="subscription login expired")
        return original(instructions, context, output_schema)

    session.adapter.generate = failing
    result = session.revise("Use a0 = 0.3")
    assert not result.accepted and "login expired" in result.trace.error
    assert session.plan is not None and plan_hash(session.plan) == reviewed
    session.adapter.generate = original
    session.confirm_and_run("Test analyst")
    assert session.record is not None and session.plan["confirmation"]["confirmed_by"] == "Test analyst"


def test_compare_all_from_the_dashboard_session(session):
    """The dashboard's compare-all button: the program drafts the plan, the analyst confirms, the table and explanation follow."""
    not_saved = ["DISCOUNT_PRIOR", "TEST_THEN_POOL", "COMMENSURATE", "EB_RMAP"]     # the saved example run has no results for these
    result = session.compare_all({"exclude": not_saved})
    assert result.accepted and session.state["status"] == "needs_review"
    assert session.adapter.calls == [] and not session.engine_calls       # no model call, nothing executed before confirmation
    assert session.state["screening"]["covariates"]["verdict"] == "no_covariates"
    assert [c["method_id"] for c in session.plan["configurations"]] == ["NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "SAM"]
    assert session.plan["agent"]["backend"] == "none" and not session.blocking_issues()
    session.confirm_and_run("Test analyst")
    assert session.state["status"] == "complete" and session.explanation.verified
    assert [r["config_id"] for r in session.state["comparison"]] == [c["config_id"] for c in session.plan["configurations"]]
    assert session.correspondence()["mismatches"] == []
    # screening again with other options starts from scratch and needs a new confirmation
    again = session.compare_all({"exclude": not_saved + ["SAM"]})
    assert again.accepted and session.record is None and "SAM" not in [c["method_id"] for c in session.plan["configurations"]]
    with_grids = session.compare_all({"exclude": not_saved, "grids": True})
    assert with_grids.accepted and [g["base_config_id"] for g in session.plan["sensitivity"]] == ["pp_fixed", "rmap", "sam"]


def test_planning_agent_starts_from_the_code_recommendation(session, dataset):
    from dynborrow.screening import comparison_plan
    session.draft("Compare the borrowing methods on this dataset")
    human = json.loads(next(m["content"] for m in session.adapter.calls[0]["messages"] if m["role"] == "human"))
    draft = human["starting_draft"]
    want = comparison_plan(dataset, session.register, None, request_text="Compare the borrowing methods on this dataset")
    assert [c["method_id"] for c in draft["configurations"]] == [c["method_id"] for c in want["configurations"]]
    assert [c["method_id"] for c in draft["configurations"]][:2] == ["NO_BORROW", "FULL_POOL"]
    assert any("platform example value" in q for q in draft["review_questions"])
    assert draft["decision_rules"] == [] and want["decision_rules"]      # the cut-off is the analyst's (rule 9)
    # the draft drops the example rule, so it must not carry the question about that rule's cut-off either
    assert any(q.startswith("Decision rule ") for q in want["review_questions"])
    assert not any(q.startswith("Decision rule ") or "0.975" in q for q in draft["review_questions"])


def test_starting_draft_shows_continuous_ps_sam_delta_as_an_example_value(tmp_path):
    # PS_SAM 1.2: continuous delta is required and the draft carries the clinical margin, as for SAM; no question may read
    # "None (platform example value)"
    path = EXAMPLES_DIR / "datasets" / "synthetic_pscl_continuous_imbalanced_v1.json"
    ds = json.loads(path.read_text())
    adapter = Adapter(workflow.example_template(ds))
    WorkflowSession(ds, adapter, dataset_dir=path.parent, out_root=tmp_path).draft("Compare the borrowing methods")
    human = json.loads(next(m["content"] for m in adapter.calls[0]["messages"] if m["role"] == "human"))
    draft = human["starting_draft"]
    assert "PS_SAM" in [c["method_id"] for c in draft["configurations"]]
    questions = draft["review_questions"]
    assert any(q.startswith("PS_SAM: ") and "(platform example value)" in q for q in questions)
    assert not any("None (platform example value)" in q for q in questions)
    assert any(q.startswith("SAM: ") and "(platform example value)" in q for q in questions)   # a real example value


def test_extra_context_reaches_the_explanation_and_cannot_replace_the_request(session):
    session.draft("Compare methods")
    session.confirm_and_run("Test analyst")
    session.explain(extra_context={"primary_analysis": {"method": "SAM", "fixed": "before the run"}})
    sent = json.dumps(session.adapter.calls[-1], default=str)
    assert "primary_analysis" in sent and "before the run" in sent
    with pytest.raises(ValueError, match="may not replace request"):
        session.explain(extra_context={"request": "something else"})
