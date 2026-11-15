"""Gemini backend (google-genai). Manual function-calling loop so that the orchestration is identical to the Claude
backend: the model only sees the planning tools and must finish with submit_plan. Reads GEMINI_API_KEY / GOOGLE_API_KEY."""
from __future__ import annotations

import json
import os
import time

from ..tools import PlanningToolbox
from .base import AgentTrace, LLMBackend


class GeminiBackend(LLMBackend):
    name = "gemini"

    def __init__(self, model: str | None = None, temperature: float = 0.2):
        self.model = model or os.environ.get("DYNBORROW_GEMINI_MODEL", "gemini-2.5-pro")
        self.temperature = temperature

    def run(self, system_prompt: str, user_message: str, toolbox: PlanningToolbox, max_turns: int = 16) -> AgentTrace:
        from google import genai
        from google.genai import types

        toolbox.backend_name, toolbox.model = self.name, self.model
        trace = AgentTrace(backend=self.name, model=self.model)
        t0 = time.time()
        try:
            client = genai.Client()
            decls = [types.FunctionDeclaration(name=s.name, description=s.description, parameters_json_schema=s.input_schema) for s in toolbox.specs()]
            config = types.GenerateContentConfig(
                system_instruction=system_prompt, tools=[types.Tool(function_declarations=decls)],
                automatic_function_calling=types.AutomaticFunctionCallingConfig(disable=True), temperature=self.temperature)
            contents = [types.Content(role="user", parts=[types.Part.from_text(text=user_message)])]
            texts: list[str] = []
            usage: dict = {}
            for turn in range(max_turns):
                resp = client.models.generate_content(model=self.model, contents=contents, config=config)
                trace.turns = turn + 1
                if resp.usage_metadata is not None:
                    usage = {"prompt_tokens": resp.usage_metadata.prompt_token_count, "candidates_tokens": resp.usage_metadata.candidates_token_count,
                             "total_tokens": resp.usage_metadata.total_token_count}
                cand = resp.candidates[0] if resp.candidates else None
                if cand is None or cand.content is None:
                    break
                contents.append(cand.content)
                calls = [p.function_call for p in (cand.content.parts or []) if getattr(p, "function_call", None)]
                for p in (cand.content.parts or []):
                    if getattr(p, "text", None):
                        texts.append(p.text)
                if not calls:
                    break
                parts = []
                for fc in calls:
                    result = toolbox.dispatch(fc.name, dict(fc.args or {}))
                    parts.append(types.Part.from_function_response(name=fc.name, response={"result": result}))
                contents.append(types.Content(role="user", parts=parts))
                if getattr(toolbox, "submitted_plan", None) is not None and any(fc.name == "submit_plan" for fc in calls):   # the explanation toolbox has no plan
                    # let the model close the turn, then stop
                    resp2 = client.models.generate_content(model=self.model, contents=contents, config=config)
                    for p in (resp2.candidates[0].content.parts or []) if resp2.candidates and resp2.candidates[0].content else []:
                        if getattr(p, "text", None):
                            texts.append(p.text)
                    break
            trace.assistant_text = "\n".join(texts)
            trace.usage = usage
        except Exception as e:
            trace.error = f"{type(e).__name__}: {e}"
        trace.duration_s = round(time.time() - t0, 2)
        trace.tool_calls = [{"name": c.name, "arguments": c.arguments, "ok": not (isinstance(c.result, dict) and "error" in c.result), "at": c.at} for c in toolbox.calls]
        return trace
