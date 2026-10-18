"""Claude Agent SDK backend. Uses the developer's Claude Code login (no API key needed). The agent gets ONLY the
planning tools: built-in tools are disabled, filesystem settings and CLAUDE.md files are not loaded."""
from __future__ import annotations

import json
import os
import shutil
import tempfile
import time

from claude_agent_sdk import (AssistantMessage, ClaudeAgentOptions, ResultMessage, TextBlock, ToolUseBlock,
                              create_sdk_mcp_server, query, tool)

from ..tools import PlanningToolbox, ToolSpec
from .base import AgentTrace, LLMBackend, run_sync

SERVER = "dynborrow"


class ClaudeSDKBackend(LLMBackend):
    name = "claude_agent_sdk"

    def __init__(self, model: str = "claude-opus-5-5", effort: str = "high", max_budget_usd: float | None = None, cli_path: str | None = None):
        self.model = model
        self.effort = effort
        self.max_budget_usd = max_budget_usd
        # Prefer the Claude Code CLI installed on the machine (it holds the developer's login); the SDK's bundled
        # binary is the fallback. Override with DYNBORROW_CLAUDE_CLI.
        self.cli_path = cli_path or os.environ.get("DYNBORROW_CLAUDE_CLI") or shutil.which("claude")

    @staticmethod
    def _make_tool(spec: ToolSpec, toolbox: PlanningToolbox):
        @tool(spec.name, spec.description, spec.input_schema)
        async def _impl(args):
            result = toolbox.dispatch(spec.name, dict(args or {}))
            out = {"content": [{"type": "text", "text": json.dumps(result, default=str)}]}
            if isinstance(result, dict) and "error" in result:
                out["is_error"] = True
            return out
        return _impl

    def run(self, system_prompt: str, user_message: str, toolbox: PlanningToolbox, max_turns: int = 16) -> AgentTrace:
        specs = toolbox.specs()
        server = create_sdk_mcp_server(name=SERVER, version="0.1.0", tools=[self._make_tool(s, toolbox) for s in specs])
        workdir = tempfile.mkdtemp(prefix="dynborrow-agent-")
        options = ClaudeAgentOptions(
            system_prompt=system_prompt,
            model=self.model,
            effort=self.effort,
            tools=[],                                   # no built-in tools at all
            mcp_servers={SERVER: server},
            allowed_tools=[f"mcp__{SERVER}__{s.name}" for s in specs],
            disallowed_tools=["Agent"],                 # no subagents
            permission_mode="dontAsk",                  # anything not pre-approved is denied
            max_turns=max_turns,
            setting_sources=[],                         # SDK isolation: no settings.json, no CLAUDE.md
            cwd=workdir,
            cli_path=self.cli_path,
            env={"CLAUDE_CODE_DISABLE_CLAUDE_MDS": "1", "ENABLE_TOOL_SEARCH": "false", "CLAUDE_CODE_MAX_OUTPUT_TOKENS": "32000"},
            max_budget_usd=self.max_budget_usd,
        )
        toolbox.backend_name, toolbox.model = self.name, self.model
        t0 = time.time()
        trace = AgentTrace(backend=self.name, model=self.model)
        try:
            run_sync(self._drive(options, user_message, trace))
        except Exception as e:  # surface, never crash the dashboard
            trace.error = f"{type(e).__name__}: {e}"
        trace.duration_s = round(time.time() - t0, 2)
        trace.tool_calls = [{"name": c.name, "arguments": c.arguments, "ok": not (isinstance(c.result, dict) and "error" in c.result), "at": c.at} for c in toolbox.calls]
        return trace

    async def _drive(self, options: ClaudeAgentOptions, prompt: str, trace: AgentTrace) -> None:
        texts: list[str] = []
        tool_names: list[str] = []
        async for msg in query(prompt=prompt, options=options):
            if isinstance(msg, AssistantMessage):
                for b in msg.content:
                    if isinstance(b, TextBlock):
                        texts.append(b.text)
                    elif isinstance(b, ToolUseBlock):
                        tool_names.append(b.name)
            elif isinstance(msg, ResultMessage):
                trace.turns = msg.num_turns
                trace.usage = dict(msg.usage or {})
                trace.cost_usd = msg.total_cost_usd
                trace.raw = {"subtype": msg.subtype, "stop_reason": msg.stop_reason, "session_id": msg.session_id, "tool_use_sequence": tool_names}
                if msg.is_error:
                    trace.error = f"{msg.subtype}: {msg.result}"
        trace.assistant_text = "\n".join(t for t in texts if t)
