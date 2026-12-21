"""ASGI entry point for the separately deployed, invitation-only Studio."""
import json
import os
from contextlib import asynccontextmanager
from pathlib import Path

from starlette.applications import Starlette
from starlette.routing import Mount

from .. import REPO_ROOT
from .share_access import InvitationGate, MAX_UPLOAD_BYTES
from ..agent.adapters.subscription_cli import stop_active_processes

# Fail closed, before importing the Studio or accepting any network requests.
config_path = Path(os.environ["DYNBORROW_SHARE_CONFIG"])
config = json.loads(config_path.read_text())
if os.environ.get("DYNBORROW_SHARED") != "1" or not os.environ.get("DYNBORROW_RUNS_DIR"):
    raise RuntimeError("Shared mode and a separate runs directory are required")
if Path(os.environ["DYNBORROW_RUNS_DIR"]).resolve() == (REPO_ROOT / "runs").resolve():
    raise RuntimeError("The shared instance must use its own runs directory")

from .studio import app as studio_app  # noqa: E402

gate = InvitationGate(studio_app, invite_key=config["invite_key"], cookie_key=config["cookie_key"],
                      origin=config["origin"], path="/borrowing")

@asynccontextmanager
async def lifespan(app):
    try:
        yield
    finally:
        stop_active_processes()


app = Starlette(routes=[Mount("/borrowing", app=gate, max_body_size=MAX_UPLOAD_BYTES)], lifespan=lifespan)
