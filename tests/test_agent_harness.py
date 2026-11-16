"""Exercise real LangChain tool routing, file boundaries, and local MCP transport."""
import asyncio
import copy
import hashlib
import json
import sys

import pytest
from langchain_core.tools import tool

from dynborrow import EXAMPLES_DIR, REPO_ROOT
from dynborrow.agent.adapters import AdapterResult
from dynborrow.agent.explain import ExplanationToolbox
from dynborrow.agent.harness import run_agent
from dynborrow.agent.mcp_tools import load_mcp_config
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.agent.workflow import example_template
from dynborrow.agent.workspace import WorkspaceTools
from dynborrow.mcp import server as statistics
from dynborrow.provenance import plan_hash


class ScriptedAdapter:
    provider, model = "test", None

    def __init__(self, calls):
        self.calls, self.histories = iter(calls), []

    def generate(self, instructions, context, schema):
        self.histories.append(context)
        name, arguments = next(self.calls)
        if callable(arguments):
            arguments = arguments(context)
        return AdapterResult(provider=self.provider, status="ok", data={"content": "", "tool_calls": [
            {"name": name, "arguments_json": json.dumps(arguments)}]})


def test_agent_chooses_tools_and_observes_results(dataset, tmp_path):
    workspace = WorkspaceTools(REPO_ROOT, tmp_path)

    @tool
    def external_lookup(topic: str) -> dict:
        """Return a test reference from an external Python tool."""
        return {"topic": topic, "source": "test reference"}

    def edit_args(context):
        observation = json.loads(context["messages"][-1]["content"])
        assert observation["content"] == "draft"
        return {"path": "workspace/notes.txt", "old_text": "draft", "new_text": "reviewed",
                "expected_sha256": observation["sha256"]}

    adapter = ScriptedAdapter([
        ("describe_dataset", {}), ("list_methods", {}),
        ("get_method_doc", {"method_id": "PP_FIXED"}),
        ("external_lookup", {"topic": "power priors"}),
        ("write_file", {"path": "workspace/notes.txt", "content": "draft"}),
        ("read_file", {"path": "workspace/notes.txt"}), ("edit_file", edit_args),
        ("submit_plan", {"plan": example_template(dataset)}),
    ])
    box = PlanningToolbox(dataset)
    result = run_agent(adapter, box, stage="draft", prompt="Use tools and submit a plan.", context={},
                       filesystem=workspace, mcp_config={}, external_tools=[external_lookup])
    assert result.accepted, result.error
    assert (tmp_path / "notes.txt").read_text() == "reviewed"
    assert len(result.records) == 8 and len(result.tool_calls) == 8
    assert result.tool_calls[3]["name"] == "external_lookup"
    assert all(t["ok"] for t in result.tool_calls)
    assert any(m["role"] == "tool" for m in adapter.histories[-1]["messages"])


@pytest.mark.parametrize("path", ["workspace/../secret", "C:/secret", "project/.env", "project/benchmark/x",
                                  "workspace/C:/secret", "workspace/.env", "project/engines/renv/library/x",
                                  "workspace/NUL.txt", "workspace/trailing."])
def test_workspace_rejects_unmounted_and_secret_paths(tmp_path, path):
    with pytest.raises(ValueError):
        WorkspaceTools(REPO_ROOT, tmp_path).resolve(path)


def test_workspace_requires_fresh_hash_and_protects_project(tmp_path):
    files = WorkspaceTools(REPO_ROOT, tmp_path)
    files.write_file("workspace/note.md", "one")
    with pytest.raises(ValueError, match="hash"):
        files.write_file("workspace/note.md", "two")
    with pytest.raises(ValueError, match="read-only"):
        files.write_file("project/README.md", "oops")
    files.edit_file("workspace/note.md", "one", "two", hashlib.sha256(b"one").hexdigest())
    assert files.read_file("workspace/note.md")["content"] == "two"
    assert files.search_files("two", "workspace")["matches"][0]["line"] == 1


def test_agent_budget_and_tool_error_feedback(dataset, tmp_path):
    adapter = ScriptedAdapter([("read_file", {"path": "project/.env"}), ("list_methods", {})])
    result = run_agent(adapter, PlanningToolbox(dataset), stage="draft", prompt="inspect", context={},
                       filesystem=WorkspaceTools(REPO_ROOT, tmp_path), mcp_config={}, max_model_calls=2)
    assert not result.accepted and "budget" in result.error
    assert result.tool_calls[0]["ok"] is False
    assert "error" in adapter.histories[1]["messages"][-1]["content"]


def test_agent_calculates_from_results_before_explaining(dataset, tmp_path):
    plan = example_template(dataset)
    results = [json.loads((EXAMPLES_DIR / "runs/synthetic_concordant_v1" /
                          f"{c['config_id']}.result.json").read_text()) for c in plan["configurations"]]
    box = ExplanationToolbox(plan, results, dataset)
    adapter = ScriptedAdapter([
        ("get_results", {}),
        ("calculate", {"op": "difference", "a": "configurations/no_borrow/estimates/p_control/point",
                       "b": "configurations/full_pool/estimates/p_control/point"}),
        ("submit_explanation", {"text": "NO_BORROW minus FULL_POOL control estimate: {{calc/1}}."}),
    ])
    result = run_agent(adapter, box, stage="explain", prompt="calculate and explain", context={},
                       filesystem=WorkspaceTools(REPO_ROOT, tmp_path), mcp_config={})
    assert result.accepted, result.error
    assert box.explanation["check"]["verified"] and "{{" not in box.explanation["text"]


def test_mcp_config_requires_explicit_tool_allowlist(tmp_path):
    path = tmp_path / "mcp.json"
    path.write_text(json.dumps({"servers": {"stats": {"connection": {}, "tools": []}}}))
    with pytest.raises(ValueError, match="allowlist"):
        load_mcp_config(path)


def test_statistics_mcp_in_process_and_approval(dataset, tmp_path, monkeypatch):
    from langchain.mcp import MCPAdapter

    async def read_only():
        async with MCPAdapter(statistics.create_server()) as client:
            tools = {t.name: t for t in await client.list_tools()}
            assert "run_approved_analysis" not in tools
            response = await tools["get_statistical_method"].ainvoke({"method_id": "PP_FIXED"})
            assert "PP_FIXED" in str(response) and "a0" in str(response)
    asyncio.run(read_only())

    plan = example_template(dataset)
    with pytest.raises(ValueError, match="host-approved"):
        statistics.create_server(approved_plan=plan, dataset=dataset)
    plan["status"] = "confirmed"
    plan["confirmation"] = {"confirmed_by": "tester", "confirmed_at": "2026-11-15T00:00:00",
                            "plan_hash": plan_hash(plan)}
    original = copy.deepcopy(plan)
    calls = []

    class Record:
        def to_dict(self):
            return {"run_id": "test-run", "plan_hash": plan_hash(original), "results": []}

    def execute(bound, data, **kwargs):
        assert bound == original
        calls.append(bound)
        return Record()

    monkeypatch.setattr(statistics, "run_plan", execute)
    server = statistics.create_server(approved_plan=plan, dataset=dataset, out_root=tmp_path)
    plan["configurations"].clear()  # The MCP host owns a snapshot, not a mutable caller plan.

    async def run():
        async with MCPAdapter(server) as client:
            tools = {t.name: t for t in await client.list_tools()}
            await tools["run_approved_analysis"].ainvoke({})
            await tools["run_approved_analysis"].ainvoke({})
    asyncio.run(run())
    assert len(calls) == 1


def test_statistics_mcp_stdio_in_agent(dataset, tmp_path):
    config = {"stats": {"connection": {"command": sys.executable,
                                      "args": ["-m", "dynborrow.mcp.server"]},
                        "tools": ["get_statistical_method"]}}
    adapter = ScriptedAdapter([
        ("mcp__stats__get_statistical_method", {"method_id": "PP_FIXED"}),
        ("submit_plan", {"plan": example_template(dataset)}),
    ])
    result = run_agent(adapter, PlanningToolbox(dataset), stage="draft", prompt="inspect and submit", context={},
                       filesystem=WorkspaceTools(REPO_ROOT, tmp_path), mcp_config=config)
    assert result.accepted, result.error
    assert result.tool_calls[0]["ok"]
    assert "PP_FIXED" in str(adapter.histories[1]["messages"][-1]["content"])
