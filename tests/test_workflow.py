"""Exercise real graph checkpoints and validators with fake generation/execution."""
import copy
import json
from unittest.mock import Mock

import pytest
from langgraph.types import Command

from dynborrow import EXAMPLES_DIR
from dynborrow.agent import workflow
from dynborrow.agent.adapters import AdapterResult
from dynborrow.agent.workflow import matches_example
from dynborrow.engine.runner import ExecutionRefused, RunRecord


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
    request = state["plan"]["request"]
    assert request["text"] == workflow.EXAMPLE_REQUEST            # verbatim, as the schema defines it
    assert [c["text"] for c in request["corrections"]] == ["Use a0=0.5"] and request["corrections"][0]["at"]
    assert request["received_at"]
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
    pp = next(c for c in plan["configurations"] if c["method_id"] == "PP_FIXED")
    assert template["configurations"][plan["configurations"].index(pp)]["params"]["engine"] == "analytic"   # named in the template
    plan["review_questions"] = ["Interpret the conflict diagnostics carefully."]
    assert matches_example(plan, template)
    pp["params"].pop("engine")                       # left to the default, PP_FIXED 2.0 runs hdbayes: not the example
    assert not matches_example(plan, template)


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


def test_partial_engine_failure_is_still_explained(dataset, execute):
    adapter = FakeAdapter()
    graph, config, _ = start(dataset, adapter)
    original = execute.side_effect

    def run(plan, dataset, **kwargs):
        record = original(plan, dataset, **kwargs)
        record.results[1] = {"config_id": record.results[1]["config_id"], "method_id": "FULL_POOL",
                             "status": "failed", "error": "engine unavailable"}
        return record
    execute.side_effect = run
    state = approve(graph, config)
    assert state["status"] == "complete" and state["explanation"]["check"]["verified"]
    assert "1 of 3 configurations failed" in state["warning"] and state["error"] is None
    assert adapter.contexts[-1]["failed_configurations"] == [{"config_id": state["record"]["results"][1]["config_id"],
                                                             "method_id": "FULL_POOL"}]


def test_all_configurations_failing_stops_before_explanation(dataset, execute):
    adapter = FakeAdapter()
    graph, config, _ = start(dataset, adapter)
    execute.side_effect = None
    execute.return_value = RunRecord("test", "test", "hash", "hash", "now", results=[
        {"config_id": "no_borrow", "status": "failed", "error": "no R runtime"},
        {"config_id": "full_pool", "status": "failed", "error": "no R runtime"}])
    state = approve(graph, config)
    assert state["status"] == "failed" and "no_borrow: no R runtime" in state["error"]
    assert len(adapter.contexts) == 1


def test_failed_revision_keeps_the_reviewed_plan(dataset, execute):
    adapter = FakeAdapter()
    graph, config, _ = start(dataset, adapter)
    reviewed = graph.get_state(config).interrupts[0].value["plan_hash"]
    adapter.error = True
    state = graph.invoke(Command(resume={"correction": "Use a0 = 0.3"}), config)
    assert state["status"] == "needs_review" and state["revision_failed"] and "revision failed" in state["warning"]
    assert graph.get_state(config).interrupts[0].value["plan_hash"] == reviewed
    assert state.get("corrections", []) == []                  # the correction that could not be applied is dropped
    adapter.error = False
    assert approve(graph, config)["status"] == "complete"


def test_malformed_tool_arguments_go_back_to_the_model(dataset, execute):
    class Sloppy(FakeAdapter):
        """Double-encodes badly on its first reply, then answers properly."""

        def __init__(self):
            super().__init__()
            self.seen = []

        def generate(self, instructions, context, output_schema):
            self.seen.append(context.get("format_error"))
            if len(self.seen) == 1:
                return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
                    {"name": "submit_plan", "arguments_json": '{"plan": {"schema_version": "0.1",}'}]})
            return super().generate(instructions, context, output_schema)
    adapter = Sloppy()
    _, _, state = start(dataset, adapter)
    assert state["status"] == "needs_review"
    assert adapter.seen[0] is None and "not valid JSON" in adapter.seen[1]
    assert state["trace"][0]["model_calls"] == 2


def test_plan_records_the_model_that_drafted_it(dataset, execute):
    class Reporting(FakeAdapter):
        model, effort = None, "high"
        def generate(self, instructions, context, output_schema):
            result = super().generate(instructions, context, output_schema)
            result.model_usage = {"claude-opus-5-5": {"outputTokens": 120}, "claude-haiku-5-5": {"outputTokens": 3}}
            return result
    _, _, state = start(dataset, Reporting())
    assert state["plan"]["agent"]["model"] == "claude-opus-5-5" and state["plan"]["agent"]["effort"] == "high"
    _, _, state = start(dataset, FakeAdapter())
    assert state["plan"]["agent"]["model"] == "test" and "effort" not in state["plan"]["agent"]


def test_failed_results_never_become_references(dataset, execute):
    # a result that failed the result-schema check keeps its (rejected) estimates; they must not be quotable
    adapter = FakeAdapter(texts=["FULL_POOL control estimate is {{configurations/full_pool/estimates/p_control/point}}."])
    graph, config, _ = start(dataset, adapter)
    original = execute.side_effect

    def run(plan, dataset, **kwargs):
        record = original(plan, dataset, **kwargs)
        rejected = dict(record.results[1], status="failed", error="result failed schema validation: test")
        record.results[1] = rejected
        return record
    execute.side_effect = run
    state = approve(graph, config)
    assert state["explanation_attempts"] == 2 and state["explanation"]["check"]["verified"]
    assert "full_pool/estimates" not in state["explanation"]["text"]


def test_corrections_reach_the_explanation(dataset, execute):
    adapter = FakeAdapter(plans=[missing_plan(dataset)])
    graph, config, _ = start(dataset, adapter)
    graph.invoke(Command(resume={"correction": "Explain the results in Chinese"}), config)
    assert approve(graph, config)["status"] == "complete"
    assert adapter.contexts[-1]["corrections"] == ["Explain the results in Chinese"]


def test_format_retries_stay_within_the_call_budget(dataset, execute):
    class Sloppy(FakeAdapter):
        def generate(self, instructions, context, output_schema):
            return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
                {"name": "submit_plan", "arguments_json": "{not json"}]})
    _, _, state = start(dataset, Sloppy(), max_model_calls=1)
    assert state["status"] == "failed" and "not valid JSON" in state["error"]
    assert state["trace"][0]["model_calls"] == 1


def test_example_task_starts_from_its_own_template(dataset, execute):
    adapter = FakeAdapter()
    start(dataset, adapter)
    assert adapter.contexts[0]["starting_draft"] == adapter.contexts[0]["example_template"]
