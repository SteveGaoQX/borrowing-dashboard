from __future__ import annotations

import asyncio
import threading
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any

from ..tools import PlanningToolbox


@dataclass
class AgentTrace:
    backend: str
    model: str
    turns: int = 0
    assistant_text: str = ""
    tool_calls: list[dict] = field(default_factory=list)
    usage: dict = field(default_factory=dict)
    cost_usd: float | None = None
    duration_s: float = 0.0
    error: str | None = None
    raw: dict = field(default_factory=dict)


class LLMBackend(ABC):
    name: str = "abstract"
    model: str = ""

    @abstractmethod
    def run(self, system_prompt: str, user_message: str, toolbox: PlanningToolbox, max_turns: int = 16) -> AgentTrace:
        """Drive one planning conversation: the model may call the toolbox's tools and must end with submit_plan."""


def run_sync(coro) -> Any:
    """Run a coroutine from sync code, also when an event loop is already running (e.g. inside Shiny)."""
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return asyncio.run(coro)
    box: dict[str, Any] = {}

    def _runner():
        try:
            box["value"] = asyncio.run(coro)
        except BaseException as e:  # propagate to the caller thread
            box["error"] = e

    t = threading.Thread(target=_runner, daemon=True)
    t.start()
    t.join()
    if "error" in box:
        raise box["error"]
    return box["value"]
