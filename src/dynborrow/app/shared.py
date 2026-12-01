"""ASGI entry point for the separately deployed, invitation-only Studio."""
import json
import os
from pathlib import Path

from starlette.applications import Starlette
from starlette.routing import Mount

from .. import REPO_ROOT
from .share_access import InvitationGate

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
app = Starlette(routes=[Mount("/borrowing", app=gate)])
