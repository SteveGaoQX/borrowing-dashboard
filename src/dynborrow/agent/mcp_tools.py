"""Explicitly configured MCP connections, adapted to namespaced LangChain tools."""
from __future__ import annotations

import asyncio
import json
import os
import re
import sys
from contextlib import AsyncExitStack, asynccontextmanager
from pathlib import Path

from langchain_core.tools import StructuredTool

from .. import REPO_ROOT


def load_mcp_config(path: Path | None = None) -> dict:
    configured = path or os.environ.get("DYNBORROW_MCP_CONFIG")
    if not configured:
        return {}
    config_path = Path(configured)
    if not config_path.is_absolute():
        config_path = REPO_ROOT / config_path
    data = json.loads(config_path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or set(data) != {"servers"} or not isinstance(data["servers"], dict):
        raise ValueError("MCP config must contain a servers object")
    for name, server in data["servers"].items():
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,31}", name):
            raise ValueError("MCP server names must be short alphanumeric identifiers")
        if (not isinstance(server, dict) or set(server) != {"connection", "tools"}
                or not isinstance(server["connection"], dict)
                or not isinstance(server["tools"], list) or not server["tools"]
                or any(not isinstance(t, str) or not t for t in server["tools"])):
            raise ValueError(f"MCP server {name} requires connection and an explicit nonempty tools allowlist")
    def expand(value):
        if isinstance(value, str):
            return value.replace("${PYTHON}", sys.executable).replace("${PROJECT_ROOT}", str(REPO_ROOT))
        if isinstance(value, list):
            return [expand(v) for v in value]
        if isinstance(value, dict):
            return {k: expand(v) for k, v in value.items()}
        return value
    return expand(data["servers"])


@asynccontextmanager
async def mcp_tools(config: dict):
    if not config:
        yield []
        return
    from langchain.mcp import MCPAdapter

    async with AsyncExitStack() as stack:
        tools = []
        for name, server in config.items():
            adapter = MCPAdapter({"mcpServers": {"service": server["connection"]}})
            await asyncio.wait_for(stack.enter_async_context(adapter), timeout=30)
            available = await asyncio.wait_for(adapter.list_tools(), timeout=30)
            by_name = {t.name: t for t in available}
            missing = set(server["tools"]) - by_name.keys()
            if missing:
                raise ValueError(f"MCP server {name} does not expose configured tools: {sorted(missing)}")
            for tool_name in server["tools"]:
                original = by_name[tool_name]

                async def call(_original=original, **kwargs):
                    return await asyncio.wait_for(_original.ainvoke(kwargs), timeout=60)

                tools.append(StructuredTool(
                    name=f"mcp__{name}__{tool_name}", description=original.description,
                    args_schema=original.args_schema or original.get_input_schema(), coroutine=call))
        yield tools
