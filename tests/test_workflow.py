"""Exercise real graph checkpoints and validators with fake generation/execution."""
import copy
import json
from unittest.mock import Mock

import pytest
from langgraph.types import Command

from dynborrow import EXAMPLES_DIR
from dynborrow.agent import workflow
from dynborrow.agent.adapters import AdapterResult
from dynborrow.engine.runner import ExecutionRefused, RunRecord
from scripts.smoke_workflow import matches_example


class FakeAdapter:
    provider = "fake"
    model = "test"

    def __init__(self, plans=None, texts=None, error=False):
        self.plans = iter(plans or [])
        self.texts = iter(texts or [])
        self.contexts = []
        self.error = error

    def generate(self, instructions, context, output_schema):
        history = context["messages"]
        context = json.loads(next(m["content"] for m in history if m["role"] == "human"))
        if history[-1]["role"] == "tool":
            context["feedback"] = json.loads(history[-1]["content"])
        self.contexts.append(context)
        if self.error:
            return AdapterResult(self.provider, error="subscription unavailable")
        if "plan_schema" in context:
            plan = next(self.plans, context["example_template"])
            name, arguments = "submit_plan", {"plan": plan}
        else:
            name, arguments = "submit_explanation", {"text": next(self.texts, "NO_BORROW control estimate is "
                                 "{{configurations/no_borrow/estimates/p_control/point}}.")}
        data = {"content": "", "tool_calls": [{"name": name, "arguments_json": json.dumps(arguments)}]}
        return AdapterResult(self.provider, status="ok", data=data)


@pytest.fixture
def execute(monkeypatch):
    def run(plan, dataset, **kwargs):
        results = [json.loads((EXAMPLES_DIR / "runs" / "synthetic_concordant_v1" /
                              f"{c['config_id']}.result.json").read_text())
                   for c in plan["configurations"]]
        return RunRecord("test-run", plan["plan_id"], workflow.plan_hash(plan),
                         plan["dataset_ref"]["data_hash"], "test-time", results=results)
    mock = Mock(side_effect=run)
    monkeypatch.setattr(workflow, "run_plan", mock)
    return mock


def start(dataset, adapter=None, **kwargs):
    graph = workflow.build_example_workflow(adapter or FakeAdapter(), dataset, **kwargs)
    config = {"configurable": {"thread_id": "test"}}
    state = graph.invoke({"request": workflow.EXAMPLE_REQUEST}, config)
    return graph, config, state


def approve(graph, config, **overrides):
    review = graph.get_state(config).interrupts[0].value
    return graph.invoke(Command(resume={"approved": True, "confirmed_by": "tester",
                                        "plan_hash": review["plan_hash"], **overrides}), config)


def test_complete_chain_requires_confirmation(dataset, execute):
    adapter = FakeAdapter()
    graph, config, state = start(dataset, adapter)
    assert state["status"] == "needs_review"
    assert state["plan"]["status"] == "draft"
    execute.assert_not_called()
    state = approve(graph, config)
    assert state["status"] == "complete"
    assert state["explanation"]["check"]["verified"]
    assert state["record"]["plan_hash"] == state["approved_hash"]
    assert execute.call_args.args[0]["status"] == "confirmed"
    assert [t["stage"] for t in state["trace"]] == ["draft", "explain"]
    assert state["trace"][0]["tool_calls"][0]["name"] == "submit_plan"
    assert state["trace"][1]["tool_calls"][0]["name"] == "submit_explanation"
    # Reading a finished checkpoint does not re-run an engine.
    assert graph.invoke(None, config)["status"] == "complete"
    execute.assert_called_once()


@pytest.mark.parametrize("answer,status", [({"approved": False}, "cancelled"),
                                          ({"plan_hash": "stale"}, "failed")])
def test_rejected_or_stale_confirmation_never_executes(dataset, execute, answer, status):
    graph, config, _ = start(dataset)
    assert approve(graph, config, **answer)["status"] == status
    execute.assert_not_called()


def test_model_cannot_confirm(dataset, execute):
    plan = workflow.example_template(dataset)
    plan.update(status="confirmed", confirmation={"confirmed_by": "model", "plan_hash": "fake"})
    _, _, state = start(dataset, FakeAdapter(plans=[plan]))
    assert state["status"] == "needs_review"
    assert "confirmation" not in state["plan"]
    execute.assert_not_called()


def test_invalid_plan_retries_then_stops(dataset, execute):
    adapter = FakeAdapter(plans=["not json", "[]"])
    _, _, state = start(dataset, adapter, max_attempts=2)
    assert state["status"] == "failed"
    assert state["plan_attempts"] == 2
    assert adapter.contexts[1]["feedback"]
    execute.assert_not_called()


def test_invalid_plan_can_be_repaired(dataset, execute):
    _, _, state = start(dataset, FakeAdapter(plans=["not json"]))
    assert state["status"] == "needs_review"
    assert state["plan_attempts"] == 2
    execute.assert_not_called()


def test_out_of_scope_plan_does_not_execute(dataset, execute):
    plan = workflow.example_template(dataset)
    plan["sensitivity"] = [{"base_config_id": "pp_a0_0.5", "param": "a0", "values": [0.2]}]
    _, _, state = start(dataset, FakeAdapter(plans=[plan]), max_attempts=1)
    assert state["status"] == "failed"
    execute.assert_not_called()


def missing_plan(dataset):
    plan = workflow.example_template(dataset)
    plan["missing_specifications"] = [{"field": "a0", "question": "Which discount?", "blocking": True}]
    return plan


def test_blocking_question_cannot_be_approved(dataset, execute):
    graph, config, _ = start(dataset, FakeAdapter(plans=[missing_plan(dataset)]))
    assert graph.get_state(config).interrupts[0].value["kind"] == "clarification"
    assert approve(graph, config)["status"] == "failed"
    execute.assert_not_called()


def test_analyst_correction_redrafts_and_requires_new_confirmation(dataset, execute):
    adapter = FakeAdapter(plans=[missing_plan(dataset)])
    graph, config, _ = start(dataset, adapter)
    state = graph.invoke(Command(resume={"correction": "Use a0=0.5"}), config)
    assert state["status"] == "needs_review"
    assert adapter.contexts[-1]["corrections"] == ["Use a0=0.5"]
    assert "Use a0=0.5" in state["plan"]["request"]["text"]
    execute.assert_not_called()
    assert approve(graph, config)["status"] == "complete"


def test_adapter_error_never_executes(dataset, execute):
    _, _, state = start(dataset, FakeAdapter(error=True))
    assert state["status"] == "failed"
    assert state["error"] == "subscription unavailable"
    execute.assert_not_called()


@pytest.mark.parametrize("refused", [False, True])
def test_engine_failure_stops_explanation(dataset, execute, refused):
    adapter = FakeAdapter()
    graph, config, _ = start(dataset, adapter)
    if refused:
        execute.side_effect = ExecutionRefused("dataset changed")
    else:
        execute.side_effect = None
        execute.return_value = RunRecord("test", "test", "hash", "hash", "now", results=[
            {"config_id": "no_borrow", "status": "failed", "error": "no R runtime"}])
    assert approve(graph, config)["status"] == "failed"
    assert len(adapter.contexts) == 1


@pytest.mark.parametrize("repair", [False, True])
def test_explanation_validation_retry(dataset, execute, repair):
    adapter = FakeAdapter(texts=["The estimate is 99."] * (1 if repair else 2))
    graph, config, _ = start(dataset, adapter, max_attempts=2)
    state = approve(graph, config)
    assert state["status"] == ("complete" if repair else "failed")
    assert state["explanation_attempts"] == 2
    assert state["explanation"]["check"]["verified"] is repair
    assert adapter.contexts[-1]["feedback"]["problems"]
    execute.assert_called_once()


def test_checkpoint_plan_edit_invalidates_review_hash(dataset, execute):
    graph, config, _ = start(dataset)
    review = graph.get_state(config).interrupts[0].value
    edited = copy.deepcopy(review["plan"])
    edited["execution"]["seed"] += 1
    graph.update_state(config, {"plan": edited})
    state = graph.invoke(Command(resume={"approved": True, "confirmed_by": "tester",
                                        "plan_hash": review["plan_hash"]}), config)
    assert state["status"] == "failed"
    execute.assert_not_called()


def test_confirmation_check_repeats_at_execution(dataset, execute):
    graph, config, state = start(dataset)
    plan = copy.deepcopy(state["plan"])
    digest = workflow.plan_hash(plan)
    plan["status"] = "confirmed"
    plan["confirmation"] = {"confirmed_by": "tester", "plan_hash": digest}
    plan["execution"]["seed"] += 1
    graph.update_state(config, {"plan": plan, "approved_hash": digest, "status": "confirmed"},
                       as_node="review")
    assert graph.invoke(None, config)["status"] == "failed"
    execute.assert_not_called()


def test_noninteractive_confirmation_accepts_explicit_defaults_and_notes(dataset):
    template = workflow.example_template(dataset)
    plan = copy.deepcopy(template)
    plan["configurations"][-1]["params"]["engine"] = "analytic"
    plan["review_questions"] = ["Interpret the conflict diagnostics carefully."]
    assert matches_example(plan, template)


@pytest.mark.parametrize("change", ["discount", "prior", "draws", "question", "method"])
def test_noninteractive_confirmation_rejects_changed_specifications(dataset, change):
    template = workflow.example_template(dataset)
    plan = copy.deepcopy(template)
    if change == "discount":
        plan["configurations"][-1]["params"]["a0"] = 0.9
    elif change == "prior":
        plan["estimand"]["treatment_prior"]["a"] = 2
    elif change == "draws":
        plan["execution"]["n_draws"] = 100000
    elif change == "question":
        plan["missing_specifications"] = missing_plan(dataset)["missing_specifications"]
    else:
        plan["configurations"].pop()
    assert not matches_example(plan, template)
