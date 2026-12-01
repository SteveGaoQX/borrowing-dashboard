import json
import time

import pytest
from starlette.applications import Starlette
from starlette.responses import PlainTextResponse
from starlette.routing import Mount
from starlette.testclient import TestClient
from starlette.websockets import WebSocket, WebSocketDisconnect

from dynborrow.app.share_access import COOKIE, InvitationGate
from dynborrow.app.shared_runtime import ENGINE_SLOT, launch_shared, make_shared_adapter

ORIGIN = "https://studio.example.test"
INVITE = "a" * 48


async def inner(scope, receive, send):
    if scope["type"] == "websocket":
        ws = WebSocket(scope, receive, send)
        await ws.accept()
        await ws.send_json({"config": {"sessionId": "test-session"}})
        await ws.receive()
    else:
        await PlainTextResponse("private studio")(scope, receive, send)


@pytest.fixture
def setup():
    gate = InvitationGate(inner, invite_key=INVITE, cookie_key="b" * 48, origin=ORIGIN)
    app = Starlette(routes=[Mount("/borrowing", app=gate)])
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
        assert not gate.owners


def test_rotation_revokes_existing_cookies(setup):
    gate, app = setup
    with TestClient(app, base_url=ORIGIN) as client:
        login(client)
        gate.cookie_key = b"rotated" * 8
        assert "private studio" not in client.get("/borrowing/").text


def test_host_selected_model_cannot_be_overridden_by_browser_inputs():
    adapter = make_shared_adapter("claude_code", model="other-model", effort="low")
    assert (adapter.provider, adapter.model, adapter.effort) == ("codex", "gpt-5.6-sol", "high")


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
