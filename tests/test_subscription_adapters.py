import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from dynborrow.agent.adapters import CodexAdapter, ClaudeCodeAdapter, make_adapter
from dynborrow.agent.adapters import subscription_cli as cli


SCHEMA = {"type": "object", "properties": {"answer": {"type": "string"}},
          "required": ["answer"], "additionalProperties": False}
VALUE = {"answer": "中文; literal $(text) & quotes \" stay intact"}


def completed(stdout="", stderr="", code=0):
    return subprocess.CompletedProcess([], code, stdout, stderr)


@pytest.fixture(autouse=True)
def no_cli_settings(monkeypatch):
    """The developer's own .env settings (model, effort, CLI path) must not leak into these tests."""
    for prefix in cli.ENV_PREFIX.values():
        for suffix in ("_MODEL", "_EFFORT", "_CLI"):
            monkeypatch.delenv(prefix + suffix, raising=False)


@pytest.fixture
def transport(monkeypatch):
    calls = []
    monkeypatch.setattr(cli, "_resolve_command", lambda name, path: [name])

    def run(args, **kwargs):
        calls.append((args, kwargs))
        if "login" in args:
            return completed(stderr="Logged in using ChatGPT")
        if "auth" in args:
            return completed(json.dumps({"loggedIn": True, "authMethod": "claude.ai"}))
        if args[0] == "codex":
            Path(args[args.index("--output-last-message") + 1]).write_text(json.dumps(VALUE), encoding="utf-8")
            return completed('\n'.join([
                '{"type":"thread.started","thread_id":"test-session"}',
                '{"type":"turn.completed","usage":{"input_tokens":12,"output_tokens":3}}',
            ]))
        return completed(json.dumps({"type": "result", "subtype": "success", "is_error": False,
                                     "structured_output": VALUE, "session_id": "test-session",
                                     "usage": {"input_tokens": 12}, "modelUsage": {"test-model": {}}}))

    monkeypatch.setattr(cli, "_run", run)
    return calls


@pytest.mark.parametrize("adapter", [CodexAdapter, ClaudeCodeAdapter])
def test_structured_response_and_literal_input(adapter, transport):
    result = adapter(model="chosen-model").generate("Return the answer", VALUE, SCHEMA)
    assert result.status == "ok" and result.data == VALUE
    assert result.auth_mode == "subscription" and result.session_id == "test-session"
    assert result.usage["input_tokens"] == 12
    args, kwargs = transport[-1]
    assert "chosen-model" in args
    assert VALUE["answer"] not in args  # user context goes through stdin, never a shell
    assert json.dumps(VALUE, ensure_ascii=False) in kwargs["stdin"]
    assert not Path(kwargs["cwd"]).exists()  # temporary input/output cleaned after parsing


@pytest.mark.parametrize("adapter", [CodexAdapter, ClaudeCodeAdapter])
def test_local_schema_validation_rejects_provider_output(adapter, transport):
    schema = {**SCHEMA, "properties": {"answer": {"type": "integer"}}}
    result = adapter().generate("Answer", {}, schema)
    assert result.error_code == "invalid_output" and result.data is None


@pytest.mark.parametrize("adapter,auth", [
    (CodexAdapter, completed(stderr="Logged in using an API key")),
    (ClaudeCodeAdapter, completed('{"loggedIn":true,"authMethod":"api_key"}')),
    (ClaudeCodeAdapter, completed('{"loggedIn":false,"authMethod":"none"}')),
    (ClaudeCodeAdapter, completed('null')),
])
def test_no_subscription_means_no_inference(adapter, auth, transport, monkeypatch):
    count = []
    monkeypatch.setattr(cli, "_run", lambda *a, **k: count.append(a) or auth)
    result = adapter().generate("Answer", {}, SCHEMA)
    assert result.error_code == "authentication_required"
    assert len(count) == 1 and result.auth_mode is None


def test_api_overrides_removed_without_mutating_parent(monkeypatch):
    for name in ("OPENAI_API_KEY", "CODEX_API_KEY", "OPENAI_BASE_URL", "ANTHROPIC_API_KEY",
                 "ANTHROPIC_AUTH_TOKEN", "CLAUDE_CODE_USE_BEDROCK", "CLAUDECODE"):
        monkeypatch.setenv(name, "test-value")
    monkeypatch.setenv("CLAUDE_CODE_OAUTH_TOKEN", "subscription-token")
    env = cli._subscription_env()
    assert "OPENAI_API_KEY" not in env and "ANTHROPIC_AUTH_TOKEN" not in env
    assert "CLAUDE_CODE_USE_BEDROCK" not in env and "CLAUDECODE" not in env
    assert env["CLAUDE_CODE_OAUTH_TOKEN"] == "subscription-token"
    assert os.environ["OPENAI_API_KEY"] == "test-value"


def test_cli_error_does_not_become_success(transport, monkeypatch):
    original = cli._run
    def run(args, **kwargs):
        if "auth" in args:
            return original(args, **kwargs)
        return completed('{"is_error":true,"subtype":"error","result":"usage limit reached"}')
    monkeypatch.setattr(cli, "_run", run)
    result = ClaudeCodeAdapter().generate("Answer", {}, SCHEMA)
    assert result.error_code == "provider_error" and "usage limit" in result.error


@pytest.mark.parametrize("stdout,code,expected", [
    ('{"subtype":"success","is_error":false}', 0, "missing_output"),
    ('not json', 1, "provider_error"),
    ('{"subtype":"error_max_turns","is_error":true}', 0, "provider_error"),
])
def test_claude_incomplete_outputs(stdout, code, expected, transport, monkeypatch):
    original = cli._run
    monkeypatch.setattr(cli, "_run", lambda args, **kw: original(args, **kw) if "auth" in args else completed(stdout, code=code))
    assert ClaudeCodeAdapter().generate("Answer", {}, SCHEMA).error_code == expected


@pytest.mark.parametrize("stdout,code,expected", [
    ('{"type":"turn.failed","error":{"message":"limit"}}', 0, "provider_error"),
    ('{"type":"turn.completed","usage":{}}', 0, "missing_output"),
    ('', 1, "provider_error"),
])
def test_codex_incomplete_outputs(stdout, code, expected, transport, monkeypatch):
    original = cli._run
    monkeypatch.setattr(cli, "_run", lambda args, **kw: original(args, **kw) if "login" in args else completed(stdout, code=code))
    assert CodexAdapter().generate("Answer", {}, SCHEMA).error_code == expected


def test_invalid_schema_never_calls_cli(transport):
    result = CodexAdapter().generate("Answer", {}, {"type": "imaginary"})
    assert result.error_code == "invalid_schema" and not transport


def test_process_transport_preserves_unicode_and_metacharacters(tmp_path):
    text = json.dumps(VALUE, ensure_ascii=False)
    result = cli._run([sys.executable, "-X", "utf8", "-c", "import sys; sys.stdout.write(sys.stdin.read())"],
                      cwd=tmp_path, env=dict(os.environ), timeout=10, stdin=text)
    assert result.returncode == 0 and result.stdout == text


def test_process_timeout(tmp_path):
    with pytest.raises(cli.AdapterError, match="timeout"):
        cli._run([sys.executable, "-c", "import time; time.sleep(10)"],
                 cwd=tmp_path, env=dict(os.environ), timeout=0.2)


def test_windows_npm_wrapper_uses_native_binary(tmp_path, monkeypatch):
    shim = tmp_path / "claude.cmd"
    shim.touch()
    native = tmp_path / "node_modules" / "@anthropic-ai" / "claude-code" / "bin" / "claude.exe"
    native.parent.mkdir(parents=True)
    native.touch()
    monkeypatch.setattr(cli.shutil, "which", lambda _: str(shim))
    assert cli._resolve_command("claude", None) == [str(native)]


def test_unknown_or_missing_provider(monkeypatch):
    with pytest.raises(ValueError, match="Unknown adapter"):
        make_adapter("unknown")
    monkeypatch.setattr(cli.shutil, "which", lambda _: None)
    monkeypatch.setattr(cli, "CODEX_APP_PATHS", ())
    assert CodexAdapter().generate("Answer", {}, SCHEMA).error_code == "cli_not_found"


def test_model_effort_and_cli_from_environment(transport, monkeypatch):
    monkeypatch.setenv("DYNBORROW_CODEX_MODEL", "gpt-test")
    monkeypatch.setenv("DYNBORROW_CODEX_EFFORT", "high")
    monkeypatch.setenv("DYNBORROW_CLAUDE_EFFORT", "max")
    monkeypatch.setenv("DYNBORROW_CLAUDE_CLI", "/opt/claude")
    codex, claude = CodexAdapter(), ClaudeCodeAdapter(model="claude-test")
    assert (codex.model, codex.effort, claude.model, claude.effort, claude.cli_path) == (
        "gpt-test", "high", "claude-test", "max", "/opt/claude")
    result = codex.generate("Answer", {}, SCHEMA)
    assert result.status == "ok" and result.effort == "high"
    args = transport[-1][0]
    assert args[args.index("--model") + 1] == "gpt-test" and 'model_reasoning_effort="high"' in args
    claude.generate("Answer", {}, SCHEMA)
    args = transport[-1][0]
    assert args[args.index("--effort") + 1] == "max" and args[args.index("--model") + 1] == "claude-test"
    with pytest.raises(ValueError, match="reasoning effort"):
        CodexAdapter(effort='high" -c x="y')


def test_codex_inside_the_chatgpt_app_is_found(tmp_path, monkeypatch):
    bundled = tmp_path / "codex"
    bundled.write_text("#!/bin/sh\n")
    bundled.chmod(0o755)
    monkeypatch.setattr(cli.shutil, "which", lambda _: None)
    monkeypatch.setattr(cli, "CODEX_APP_PATHS", (tmp_path / "missing", bundled))
    assert cli._resolve_command("codex", None) == [str(bundled.resolve())]
    with pytest.raises(cli.AdapterError, match="Install claude"):
        cli._resolve_command("claude", None)
