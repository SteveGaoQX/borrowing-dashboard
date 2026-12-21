"""The Studio's server callbacks, run in a real Shiny session over the websocket (no browser): open an example, render
the method list and the setup bar, press Run and get the plan-approval dialog. Catches errors that only show when a
callback runs (a name shadowed inside a callback, a string called as a function), which reading the source cannot."""
import json
import time
import warnings

import pytest

starlette = pytest.importorskip("starlette.testclient")

OUTPUTS = ("method_panel", "setup_bar")


@pytest.fixture(scope="module")
def studio_app():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from dynborrow.app import studio
    return studio


class _Client:
    def __init__(self, ws):
        self.ws, self.msgs = ws, []

    def send(self, method: str, data: dict):
        """Send one message (every step here makes the server busy) and read up to the outputs it flushes: Shiny sends
        'busy', the messages of the callbacks, 'idle', then the values and errors of the outputs."""
        self.ws.send_text(json.dumps({"method": method, "data": data}))
        while True:
            m = json.loads(self.ws.receive_text())
            self.msgs.append(m)
            if m.get("busy") == "idle":
                break
        m = json.loads(self.ws.receive_text())
        self.msgs.append(m)
        assert "values" in m or "errors" in m, m

    def errors(self) -> dict:
        out = {}
        for m in self.msgs:
            out.update(m.get("errors") or {})
        return out

    def html(self, name: str) -> str:
        vals = [m["values"][name] for m in self.msgs if (m.get("values") or {}).get(name)]
        return vals[-1]["html"] if vals else ""

    def shown(self, key: str) -> list:
        return [m for m in self.msgs if key in json.dumps(m)]


@pytest.mark.parametrize("example", ["synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1", "synthetic_survival_v1"])
def test_open_example_render_and_run_drafts_the_plan(studio_app, example, tmp_path, monkeypatch):
    """Binary and continuous with covariates (the covariate answer and the optional-covariate methods), survival
    without: the method list and the setup bar render without an error, and Run (PP_FIXED primary, NPP beside it)
    drafts a plan and asks for approval."""
    from starlette.testclient import TestClient
    monkeypatch.setattr(studio_app, "STUDIO_RUNS", tmp_path)
    with TestClient(studio_app.app).websocket_connect("/websocket/") as ws:
        c = _Client(ws)
        c.send("init", {f".clientdata_output_{o}_hidden": False for o in OUTPUTS})
        c.send("update", {"pick_example": example})
        assert c.errors() == {}, c.errors()
        assert "Methods" in c.html("method_panel") and c.html("setup_bar")
        if "pscl" in example:
            c.send("update", {"cov_mode": "both"})
            assert c.errors() == {}, c.errors()
            assert "adjusts for covariates" in c.html("method_panel")
        for k, v in (("select_all", "none"), ("toggle_method", "PP_FIXED")):         # no primary analysis in this Studio
            c.send("update", {k: v})
        c.send("update", {"toggle_method": "NPP"})
        assert c.errors() == {}, c.errors()
        c.send("update", {"run_click": time.time()})
        assert c.errors() == {}, c.errors()
        assert not c.shown("Plan not prepared"), c.shown("Plan not prepared")
        assert c.shown("Approve the analysis plan"), [str(m)[:300] for m in c.msgs[-6:]]
