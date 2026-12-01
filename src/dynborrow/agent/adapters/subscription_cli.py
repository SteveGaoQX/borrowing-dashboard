"""Bounded JSON responses through the official, subscription-authenticated CLIs.

These wrap agent runtimes, not raw model APIs. Each call starts a fresh process in
an empty temporary directory. Domain tools and workflow execution belong to the
caller. No credentials are read from files or copied by this module.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import threading
import time
from dataclasses import dataclass, field
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import SchemaError, ValidationError


@dataclass
class AdapterResult:
    provider: str
    model: str | None = None  # requested model; None means the CLI's default
    effort: str | None = None  # requested reasoning effort; None means the CLI's default
    status: str = "error"
    data: Any = None
    usage: dict = field(default_factory=dict)
    model_usage: dict = field(default_factory=dict)
    session_id: str | None = None
    auth_mode: str | None = None
    duration_s: float = 0.0
    error_code: str | None = None
    error: str | None = None


class AdapterError(RuntimeError):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code


def _subscription_env() -> dict[str, str]:
    """Use the client's own subscription login, never an inherited API override.

Keep CLI-managed home/auth locations and an explicitly configured Claude OAuth
token. Neither tokens nor environment values are included in returned metadata.
"""
    blocked = {
        "OPENAI_API_KEY", "OPENAI_BASE_URL", "CODEX_API_KEY", "CLAUDECODE",
        "CLAUDE_CODE_API_KEY_HELPER", "CLAUDE_CODE_BASE_URL",
    }
    return {
        k: v for k, v in os.environ.items()
        if k.upper() not in blocked
        and not k.upper().startswith(("ANTHROPIC_", "CLAUDE_CODE_USE_"))
    }


# Per-provider settings from the environment (.env): model, reasoning effort and the CLI executable.
ENV_PREFIX = {"codex": "DYNBORROW_CODEX", "claude_code": "DYNBORROW_CLAUDE"}
# The Codex CLI that ships inside the ChatGPT desktop app on macOS, used when `codex` is not on PATH.
CODEX_APP_PATHS = (Path("/Applications/ChatGPT.app/Contents/Resources/codex-cli/CodexCLI.app/Contents/MacOS/codex"),)


def _resolve_command(name: str, cli_path: str | None) -> list[str]:
    found = shutil.which(cli_path or name)
    if not found and not cli_path and name == "codex":
        found = next((str(p) for p in CODEX_APP_PATHS if p.is_file() and os.access(p, os.X_OK)), None)
    if not found:
        raise AdapterError("cli_not_found", f"Install {name} or supply its executable as cli_path.")
    path = Path(found).resolve()
    # Never invoke npm batch/PowerShell shims through a shell: schema arguments
    # and user content must remain literal, including quotes and metacharacters.
    if path.suffix.lower() in (".cmd", ".bat", ".ps1"):
        if name == "claude":
            package = path.parent / "node_modules" / "@anthropic-ai" / "claude-code"
            native = package / "bin" / "claude.exe"
            if native.is_file():
                return [str(native)]
            script = package / "cli.js"
            node = shutil.which("node")
            if script.is_file() and node:
                return [node, str(script)]
        raise AdapterError("unsupported_launcher", f"Use the native {name} executable, not {path.name}.")
    return [str(path)]


_PROCESS_LOCK = threading.Lock()
_ACTIVE_PROCESSES: set[subprocess.Popen] = set()
_STOPPING = False


def _kill_process_group(proc):
    # Detached CLI groups must be stopped on both timeout and application shutdown.
    if os.name == "nt":
        try:
            subprocess.run(["taskkill.exe", "/PID", str(proc.pid), "/T", "/F"],
                           capture_output=True, creationflags=subprocess.CREATE_NO_WINDOW, timeout=10)
        except (OSError, subprocess.SubprocessError):
            pass
    else:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    if proc.poll() is None:
        proc.kill()


def stop_active_processes():
    """Prevent new CLI calls, terminate active groups, and reap their processes."""
    global _STOPPING
    with _PROCESS_LOCK:
        _STOPPING = True
        processes = list(_ACTIVE_PROCESSES)
    for proc in processes:
        _kill_process_group(proc)
    for proc in processes:
        proc.wait(timeout=10)


def _run(command: list[str], *, cwd: Path, env: dict[str, str],
         timeout: float, stdin: str = "") -> subprocess.CompletedProcess:
    options: dict = {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {
        "start_new_session": True,
    }
    with _PROCESS_LOCK:
        if _STOPPING:
            raise AdapterError("shutdown", "The assistant service is stopping. Please try again shortly.")
        proc = subprocess.Popen(
            command, cwd=cwd, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", **options,
        )
        _ACTIVE_PROCESSES.add(proc)
    try:
        with proc:
            try:
                stdout, stderr = proc.communicate(stdin, timeout=timeout)
            except subprocess.TimeoutExpired:
                _kill_process_group(proc)
                proc.communicate()
                raise AdapterError("timeout", f"CLI exceeded its {timeout:g}-second timeout.") from None
            return subprocess.CompletedProcess(command, proc.returncode, stdout, stderr)
    finally:
        with _PROCESS_LOCK:
            _ACTIVE_PROCESSES.discard(proc)


class _SubscriptionAdapter:
    provider: str
    executable: str

    def __init__(self, model: str | None = None, *, effort: str | None = None, timeout: float = 180,
                 cli_path: str | None = None):
        if timeout <= 0:
            raise ValueError("timeout must be positive")
        prefix = ENV_PREFIX[self.provider]
        self.model = model or os.environ.get(f"{prefix}_MODEL") or None
        self.effort = effort or os.environ.get(f"{prefix}_EFFORT") or None
        if self.effort is not None and not re.fullmatch(r"[a-z]+", self.effort):
            raise ValueError(f"reasoning effort must be a lowercase word such as high, not {self.effort!r}")
        self.cli_path = cli_path or os.environ.get(f"{prefix}_CLI") or None
        self.timeout = timeout

    def generate(self, instructions: str, context: Any, output_schema: dict) -> AdapterResult:
        """Return one locally validated JSON value, or an explicit error result.

        No implicit retries or provider/API fallback. Authentication is checked
        before inference; the CLI keeps responsibility for refreshing its login.
        """
        result = AdapterResult(provider=self.provider, model=self.model, effort=self.effort)
        started = time.monotonic()
        try:
            Draft202012Validator.check_schema(output_schema)
            schema_text = json.dumps(output_schema, ensure_ascii=False, allow_nan=False)
            prompt = (
                instructions + "\n\nContext (JSON):\n"
                + json.dumps(context, ensure_ascii=False, allow_nan=False)
                + "\n\nReturn only the requested structured response. "
                  "Use the supplied context; do not read files, run commands, or browse."
            )
            command = _resolve_command(self.executable, self.cli_path)
            env = _subscription_env()
            with tempfile.TemporaryDirectory(prefix="dynborrow-adapter-") as directory:
                cwd = Path(directory)
                self._check_auth(command, cwd, env)
                result.auth_mode = "subscription"
                self._generate(command, cwd, env, prompt, schema_text, result)
            Draft202012Validator(output_schema).validate(result.data)
            result.status = "ok"
        except AdapterError as e:
            result.error_code, result.error = e.code, str(e)
        except SchemaError as e:
            result.error_code, result.error = "invalid_schema", e.message
        except ValidationError as e:
            result.error_code, result.error = "invalid_output", e.message
        except (ValueError, TypeError) as e:
            result.error_code, result.error = "invalid_json", str(e)
        except OSError as e:
            result.error_code, result.error = "process_error", str(e)
        finally:
            result.duration_s = round(time.monotonic() - started, 3)
        if result.status != "ok":
            result.data = None
        return result


class CodexAdapter(_SubscriptionAdapter):
    provider = "codex"
    executable = "codex"

    def _check_auth(self, command, cwd, env):
        proc = _run(command + ["login", "status"], cwd=cwd, env=env, timeout=20)
        if proc.returncode or "logged in using chatgpt" not in (proc.stdout + proc.stderr).lower():
            raise AdapterError(
                "authentication_required", "Codex needs a ChatGPT subscription login. Run `codex login`.",
            )

    def _generate(self, command, cwd, env, prompt, schema_text, result):
        schema_path, output_path = cwd / "schema.json", cwd / "response.json"
        schema_path.write_text(schema_text, encoding="utf-8")
        args = command + [
            "exec", "--ignore-user-config", "--ignore-rules", "--skip-git-repo-check",
            "--ephemeral", "--sandbox", "read-only", "--json", "--color", "never",
            "--output-schema", str(schema_path), "--output-last-message", str(output_path),
            "-c", 'forced_login_method="chatgpt"', "-c", 'web_search="disabled"',
            "-c", "project_doc_max_bytes=0",
        ]
        for feature in ("shell_tool", "unified_exec", "apps", "multi_agent", "hooks", "plugins", "skill_search"):
            args += ["--disable", feature]
        if self.model:
            args += ["--model", self.model]
        if self.effort:
            args += ["-c", f'model_reasoning_effort="{self.effort}"']
        proc = _run(args + ["-"], cwd=cwd, env=env, timeout=self.timeout, stdin=prompt)
        completed = False
        for line in proc.stdout.splitlines():
            try:
                event = json.loads(line)
            except ValueError:
                continue  # non-event startup output is not a model response
            if not isinstance(event, dict):
                continue
            kind = event.get("type")
            if kind == "thread.started":
                result.session_id = event.get("thread_id")
            elif kind == "turn.completed":
                completed, result.usage = True, event.get("usage") or {}
            elif kind == "turn.failed":
                raise AdapterError("provider_error", str(event.get("error", "Codex turn failed")))
        if proc.returncode or not completed:
            raise AdapterError("provider_error", f"Codex did not complete (exit {proc.returncode}): {proc.stderr[-1200:]}")
        if not output_path.is_file():
            raise AdapterError("missing_output", "Codex completed without a structured response file.")
        result.data = json.loads(output_path.read_text(encoding="utf-8"))


class ClaudeCodeAdapter(_SubscriptionAdapter):
    provider = "claude_code"
    executable = "claude"

    def _check_auth(self, command, cwd, env):
        proc = _run(command + ["auth", "status", "--json"], cwd=cwd, env=env, timeout=20)
        try:
            auth = json.loads(proc.stdout)
        except ValueError:
            auth = {}
        if (proc.returncode or not isinstance(auth, dict) or not auth.get("loggedIn")
                or auth.get("authMethod") != "claude.ai"):
            raise AdapterError(
                "authentication_required",
                "Claude Code needs a Claude subscription login. Run `claude auth login`.",
            )

    def _generate(self, command, cwd, env, prompt, schema_text, result):
        # --bare deliberately not used: it disables subscription OAuth login.
        args = command + [
            "--safe-mode", "--print", "--output-format", "json", "--json-schema", schema_text,
            "--tools", "", "--strict-mcp-config", "--mcp-config", '{"mcpServers":{}}',
            "--setting-sources", "", "--permission-mode", "dontAsk",
            "--no-session-persistence", "--max-turns", "3",
        ]
        if self.model:
            args += ["--model", self.model]
        if self.effort:
            args += ["--effort", self.effort]
        proc = _run(args, cwd=cwd, env=env, timeout=self.timeout, stdin=prompt)
        try:
            payload = json.loads(proc.stdout)
        except ValueError:
            raise AdapterError("provider_error", f"Claude Code returned no JSON (exit {proc.returncode}): {proc.stderr[-1200:]}") from None
        if not isinstance(payload, dict):
            raise AdapterError("invalid_output", "Claude Code returned an unexpected result envelope.")
        result.session_id = payload.get("session_id")
        result.usage = payload.get("usage") or {}
        result.model_usage = payload.get("modelUsage") or {}
        if proc.returncode or payload.get("is_error") or payload.get("subtype") != "success":
            raise AdapterError("provider_error", str(payload.get("result") or payload.get("errors") or payload.get("subtype")))
        if "structured_output" not in payload:
            raise AdapterError("missing_output", "Claude Code completed without structured_output.")
        result.data = payload["structured_output"]


def make_adapter(provider: str, **kwargs) -> CodexAdapter | ClaudeCodeAdapter:
    adapters = {"codex": CodexAdapter, "claude_code": ClaudeCodeAdapter, "claude": ClaudeCodeAdapter}
    if provider not in adapters:
        raise ValueError(f"Unknown adapter {provider!r}; choose codex or claude_code.")
    return adapters[provider](**kwargs)
