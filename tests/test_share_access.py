import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest
from starlette.applications import Starlette
from starlette.responses import PlainTextResponse
from starlette.requests import Request
from starlette.routing import Mount
from starlette.testclient import TestClient
from starlette.websockets import WebSocket, WebSocketDisconnect

from dynborrow.app.share_access import COOKIE, MAX_UPLOAD_BYTES, InvitationGate
from dynborrow.app.shared_runtime import EFFORT, MODEL, ENGINE_SLOT, SharedUploads, launch_shared, make_shared_adapter

ORIGIN = "https://studio.example.test"
INVITE = "a" * 48


async def inner(scope, receive, send):
    if scope["type"] == "websocket":
        ws = WebSocket(scope, receive, send)
        await ws.accept()
        await ws.send_json({"config": {"sessionId": "test-session"}})
        await ws.receive()
    else:
        if scope["method"] == "POST":
            await Request(scope, receive).body()
        await PlainTextResponse("private studio")(scope, receive, send)


@pytest.fixture
def setup():
    gate = InvitationGate(inner, invite_key=INVITE, cookie_key="b" * 48, origin=ORIGIN)
    app = Starlette(routes=[Mount("/borrowing", app=gate, max_body_size=MAX_UPLOAD_BYTES)])
    return gate, app


def login(client):
    response = client.post("/borrowing/_access", json={"invite": INVITE}, headers={"Origin": ORIGIN})
    assert response.status_code == 200
    return response


def test_invitation_required_for_app_assets_uploads_and_websocket(setup):
    _, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        landing = client.get("/borrowing/")
        assert "invitation link" in landing.text and "private studio" not in landing.text
        assert INVITE not in landing.text
        assert landing.headers["Referrer-Policy"] == "no-referrer"
        for path in ("www/plotly.min.js", "session/secret/download/file", "session/secret/upload"):
            assert client.get("/borrowing/" + path).status_code == 401
        with pytest.raises(WebSocketDisconnect):
            with client.websocket_connect("wss://studio.example.test/borrowing/websocket/", headers={"Origin": ORIGIN}):
                pass


def test_cookie_security_and_invalid_or_expired_cookie(setup):
    gate, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        response = login(client)
        cookie = response.headers["set-cookie"]
        for flag in ("HttpOnly", "Secure", "SameSite=strict", "Path=/borrowing/"):
            assert flag in cookie
        assert client.get("/borrowing/").text == "private studio"
        for value in ("tampered", f"{int(time.time()) - 1}.{'c' * 32}"):
            value = value + "." + gate.sign(value)
            client.cookies.clear()
            client.cookies.set(COOKIE, value)
            assert "private studio" not in client.get("/borrowing/").text


def test_rejects_bad_invites_cross_origin_posts_and_oversize_body(setup):
    _, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        assert client.post("/borrowing/_access", json={"invite": INVITE}).status_code == 403
        assert client.post("/borrowing/_access", json={"invite": "wrong"}, headers={"Origin": ORIGIN}).status_code == 401
        assert client.post("/borrowing/_access", content="x" * 4097, headers={"Origin": ORIGIN}).status_code == 413
        login(client)
        assert client.post("/borrowing/something", headers={"Origin": "https://evil.test"}).status_code == 403
        with pytest.raises(WebSocketDisconnect):
            with client.websocket_connect("wss://studio.example.test/borrowing/websocket/", headers={"Origin": "https://evil.test"}):
                pass


def test_sessions_and_downloads_are_bound_to_each_browser(setup):
    gate, app = setup
    with TestClient(app, base_url=ORIGIN) as a, TestClient(app, base_url=ORIGIN) as b:
        login(a)
        login(b)
        assert a.cookies.get(COOKIE) != b.cookies.get(COOKIE)
        with a.websocket_connect("wss://studio.example.test/borrowing/websocket/", headers={"Origin": ORIGIN}) as ws:
            assert ws.receive_json()["config"]["sessionId"] == "test-session"
            assert a.get("/borrowing/session/test-session/download/file").status_code == 200
            assert b.get("/borrowing/session/test-session/download/file").status_code == 404
            original_visitor = a.cookies.get(COOKIE).split(".")[1]
            login(a)
            assert a.cookies.get(COOKIE).split(".")[1] == original_visitor
            assert a.get("/borrowing/session/test-session/download/file").status_code == 200
        assert not gate.owners


def test_rotation_revokes_existing_cookies(setup):
    gate, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        login(client)
        gate.cookie_key = b"rotated" * 8
        assert "private studio" not in client.get("/borrowing/").text


def test_host_selected_model_cannot_be_overridden_by_browser_inputs():
    adapter = make_shared_adapter("claude_code", model="other-model", effort="low")
    assert (adapter.provider, adapter.model, adapter.effort) == ("codex", MODEL, EFFORT)


def test_analysis_slot_is_released_on_errors_and_refuses_concurrent_runs():
    def launch(operation, **kwargs):
        return operation()

    ENGINE_SLOT.acquire()
    try:
        with pytest.raises(RuntimeError, match="Another shared analysis"):
            launch_shared(launch, lambda: None)
        assert launch_shared(launch, lambda: 7, activity="Screening methods") == 7
    finally:
        ENGINE_SLOT.release()
    with pytest.raises(ValueError):
        launch_shared(launch, lambda: (_ for _ in ()).throw(ValueError()))
    assert launch_shared(launch, lambda: 7) == 7
    with pytest.raises(ValueError):
        launch_shared(lambda *a, **k: (_ for _ in ()).throw(ValueError()), lambda: None)
    assert launch_shared(launch, lambda: 8) == 8


def test_http_upload_limit_applies_with_and_without_content_length(setup):
    _, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        login(client)
        data = b"x" * (MAX_UPLOAD_BYTES + 1)
        assert client.post("/borrowing/echo", content=data, headers={"Origin": ORIGIN}).status_code == 413
        assert client.post("/borrowing/echo", content=iter([data]), headers={"Origin": ORIGIN}).status_code == 413


def test_converted_uploads_survive_active_work_then_are_cleaned(tmp_path):
    store = SharedUploads(tmp_path)
    table = store.new() / "patients.csv"
    table.write_text("synthetic")
    busy = threading.Event()
    busy.set()
    store.close_when_idle(busy.is_set)
    assert table.exists()
    with pytest.raises(RuntimeError, match="ended"):
        store.new()
    busy.clear()
    deadline = time.monotonic() + 2
    while table.exists() and time.monotonic() < deadline:
        time.sleep(0.02)
    assert not store.directory.exists()
    assert tmp_path.exists()


def test_runs_directory_honors_dotenv_before_shared_app_is_imported(tmp_path):
    import dynborrow
    package = tmp_path / "src/dynborrow"
    package.mkdir(parents=True)
    shutil.copy2(dynborrow.__file__, package / "__init__.py")
    target = tmp_path / "shared-runs"
    (tmp_path / ".env").write_text(f"DYNBORROW_RUNS_DIR={target}\n")
    env = dict(os.environ, PYTHONPATH=str(tmp_path / "src"))
    env.pop("DYNBORROW_RUNS_DIR", None)
    result = subprocess.check_output([sys.executable, "-c", "import dynborrow; print(dynborrow.RUNS_DIR)"],
                                     cwd=tmp_path, env=env, text=True)
    assert result.strip() == str(target)


@pytest.mark.skipif(os.name == "nt", reason="POSIX process groups")
def test_shutdown_reaps_detached_cli_and_child(tmp_path, monkeypatch):
    from dynborrow.agent.adapters import subscription_cli as cli
    monkeypatch.setattr(cli, "_STOPPING", False)
    marker = tmp_path / "child.pid"
    code = ("import subprocess,sys,time; from pathlib import Path; "
            "p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']); "
            f"Path({str(marker)!r}).write_text(str(p.pid)); time.sleep(60)")
    results = []
    worker = threading.Thread(target=lambda: results.append(cli._run(
        [sys.executable, "-c", code], cwd=tmp_path, env=dict(os.environ), timeout=60)), daemon=True)
    worker.start()
    deadline = time.monotonic() + 3
    while not marker.exists() and time.monotonic() < deadline:
        time.sleep(0.02)
    try:
        assert marker.exists()
    finally:
        cli.stop_active_processes()
        worker.join(timeout=3)
    assert not worker.is_alive() and not cli._ACTIVE_PROCESSES
    assert results[0].returncode < 0
    child = int(marker.read_text())
    state = subprocess.run(["ps", "-p", str(child), "-o", "stat="], capture_output=True, text=True).stdout.strip()
    assert not state or state.startswith("Z")
    with pytest.raises(cli.AdapterError, match="stopping"):
        cli._run([sys.executable, "-c", "pass"], cwd=tmp_path, env=dict(os.environ), timeout=1)
