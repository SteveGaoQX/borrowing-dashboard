"""Invitation gate for HTTP, uploads/downloads, and Shiny WebSockets.

An invitation is exchanged for a signed, browser-specific cookie. Invitations live
in URL fragments, never in request URLs or access logs. The OpenAI login stays in
the host CLI; it is unrelated to this application's invitation credentials.
"""
from __future__ import annotations

import hashlib
import hmac
import json
import secrets
import time
from http.cookies import CookieError, SimpleCookie

from starlette.requests import Request
from starlette.responses import HTMLResponse, JSONResponse, PlainTextResponse
from starlette.routing import get_route_path

COOKIE = "borrowing_share"
MAX_AGE = 30 * 24 * 3600
MAX_UPLOAD_BYTES = 10 * 1024 * 1024
HEADERS = {"Cache-Control": "no-store", "Referrer-Policy": "no-referrer",
           "X-Robots-Tag": "noindex, nofollow", "X-Content-Type-Options": "nosniff",
           "X-Frame-Options": "DENY"}

LANDING = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Borrowing Studio</title>
<style>body{margin:0;background:#f6f4ee;color:#21382e;font:17px/1.6 system-ui,sans-serif}
main{max-width:540px;margin:15vh auto;padding:36px}small{letter-spacing:.12em;text-transform:uppercase}
h1{font-size:42px;line-height:1.15;margin:16px 0}p{color:#53655c}.status{padding:18px 22px;
background:white;border:1px solid #d7ded4;border-radius:12px;margin-top:30px}footer{font-size:13px;margin-top:22px;color:#64766b}</style>
</head><body><main><small>Shared research workspace</small><h1>Borrowing Studio</h1>
<p>Compare borrowing methods with external controls.</p><div class="status" id="status">Open the invitation link from Steve to enter.</div>
<footer>No installation or OpenAI login is needed.</footer></main><script>
function openInvitation(){const invite=new URLSearchParams(location.hash.slice(1)).get('invite');
if(invite){history.replaceState(null,'',location.pathname);document.getElementById('status').textContent='Opening the studio…';
fetch('./_access',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({invite})})
.then(r=>{if(!r.ok)throw Error('This invitation is no longer valid. Ask Steve for a new link.');location.reload();})
.catch(e=>document.getElementById('status').textContent=e.message);}}
addEventListener('hashchange',openInvitation);openInvitation();
</script></body></html>"""


class InvitationGate:
    def __init__(self, app, *, invite_key: str, cookie_key: str, origin: str, path="/borrowing"):
        if min(len(invite_key), len(cookie_key)) < 32:
            raise ValueError("Invitation and cookie keys must each contain at least 32 characters")
        if not origin.startswith("https://") or origin.endswith("/"):
            raise ValueError("Use an HTTPS origin without a trailing slash")
        self.app, self.invite_key, self.cookie_key = app, invite_key, cookie_key.encode()
        self.origin, self.path = origin, path
        self.owners: dict[str, str] = {}
        self.connections: dict[str, int] = {}

    def sign(self, value: str) -> str:
        return hmac.new(self.cookie_key, value.encode(), hashlib.sha256).hexdigest()

    def mint_cookie(self, visitor: str | None = None) -> str:
        value = f"{int(time.time()) + MAX_AGE}.{visitor or secrets.token_hex(16)}"
        return f"{value}.{self.sign(value)}"

    def identity(self, scope) -> str | None:
        try:
            headers = dict(scope.get("headers", []))
            cookies = SimpleCookie(headers.get(b"cookie", b"").decode())
            value = cookies[COOKIE].value
            expiry, visitor, signature = value.split(".")
            if (len(visitor) == 32 and int(expiry) > time.time()
                    and hmac.compare_digest(signature, self.sign(f"{expiry}.{visitor}"))):
                return visitor
        except (KeyError, ValueError, UnicodeError, CookieError):
            pass
        return None

    async def __call__(self, scope, receive, send):
        if scope["type"] not in {"http", "websocket"}:
            return await self.app(scope, receive, send)
        path = get_route_path(scope)
        headers = dict(scope.get("headers", []))
        origin = headers.get(b"origin", b"").decode(errors="replace")
        visitor = self.identity(scope)

        async def protected_send(message):
            if message["type"] == "http.response.start":
                message = dict(message)
                current = [(k, v) for k, v in message.get("headers", [])
                           if k.lower() not in {n.lower().encode() for n in HEADERS}]
                message["headers"] = current + [(k.lower().encode(), v.encode()) for k, v in HEADERS.items()]
            await send(message)

        if scope["type"] == "http":
            if path == "/_access" and scope["method"] == "POST":
                if origin != self.origin:
                    return await PlainTextResponse("Forbidden", 403)(scope, receive, protected_send)
                body = b""
                async for chunk in Request(scope, receive).stream():
                    body += chunk
                    if len(body) > 4096:
                        return await PlainTextResponse("Request too large", 413)(scope, receive, protected_send)
                try:
                    token = json.loads(body).get("invite", "")
                    valid = isinstance(token, str) and hmac.compare_digest(
                        hashlib.sha256(token.encode()).digest(), hashlib.sha256(self.invite_key.encode()).digest())
                except (ValueError, AttributeError):
                    valid = False
                if not valid:
                    return await PlainTextResponse("Invalid invitation", 401)(scope, receive, protected_send)
                response = JSONResponse({"ok": True})
                response.set_cookie(COOKIE, self.mint_cookie(visitor), max_age=MAX_AGE,
                                    path=self.path + "/", secure=True, httponly=True, samesite="strict")
                return await response(scope, receive, protected_send)
            if not visitor:
                response = HTMLResponse(LANDING) if path == "/" and scope["method"] == "GET" else PlainTextResponse("Invitation required", 401)
                return await response(scope, receive, protected_send)
            if scope["method"] not in {"GET", "HEAD", "OPTIONS"} and origin != self.origin:
                return await PlainTextResponse("Forbidden", 403)(scope, receive, protected_send)
            if path.startswith("/session/"):
                session_id = path.split("/", 3)[2]
                if self.owners.get(session_id) != visitor:
                    return await PlainTextResponse("Not found", 404)(scope, receive, protected_send)
            return await self.app(scope, receive, protected_send)

        # Cookie authentication alone is insufficient for WebSockets: check Origin too.
        if not visitor or origin != self.origin:
            await send({"type": "websocket.close", "code": 4403})
            return
        if self.connections.get(visitor, 0) >= 4 or sum(self.connections.values()) >= 20:
            await send({"type": "websocket.close", "code": 4429})
            return
        self.connections[visitor] = self.connections.get(visitor, 0) + 1
        owned = set()

        async def websocket_send(message):
            if message["type"] == "websocket.send" and message.get("text"):
                try:
                    config = json.loads(message["text"]).get("config", {})
                    session_id = config.get("sessionId")
                    if isinstance(session_id, str):
                        self.owners[session_id] = visitor
                        owned.add(session_id)
                except (ValueError, AttributeError):
                    pass
            await send(message)

        try:
            await self.app(scope, receive, websocket_send)
        finally:
            self.connections[visitor] -= 1
            if not self.connections[visitor]:
                del self.connections[visitor]
            for session_id in owned:
                self.owners.pop(session_id, None)
