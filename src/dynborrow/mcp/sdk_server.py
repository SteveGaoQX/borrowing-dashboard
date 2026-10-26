"""The method tools as an in-process MCP server for the Claude Agent SDK, served the same way
agent/backends/claude_sdk.py serves the planning tools (create_sdk_mcp_server). Claude sees them as
mcp__dynborrow_methods__<tool>, e.g. mcp__dynborrow_methods__rmap_binary."""
from __future__ import annotations

import asyncio
import json
from pathlib import Path

from claude_agent_sdk import create_sdk_mcp_server, tool

from .method_tools import TOOL_VERSION, MethodTool, method_tools

SERVER = "dynborrow_methods"


def sdk_tool(t: MethodTool, run_root: Path | None = None):
    @tool(t.name, t.description, t.input_schema)
    async def _impl(args):
        out = await asyncio.to_thread(t.call, dict(args or {}), run_root)  # R runs for seconds; keep the event loop free
        resp = {"content": [{"type": "text", "text": json.dumps(out, default=str)}]}
        if out.get("status") == "refused" or (out.get("result") or {}).get("status") == "failed":
            resp["is_error"] = True
        return resp
    return _impl


def create_server(run_root: Path | None = None, tools: dict[str, MethodTool] | None = None):
    tools = tools or method_tools()
    return create_sdk_mcp_server(name=SERVER, version=TOOL_VERSION, tools=[sdk_tool(t, run_root) for t in tools.values()])
