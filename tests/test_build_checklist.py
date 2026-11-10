"""scripts/build_checklist.py: the shared checklist is built from codebase/methods/*/status.json, which contributors edit
by hand (CONTRIBUTING.md); the claims column (谁在做) has to stay well formed so that nobody takes work that is claimed."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("build_checklist", REPO / "scripts" / "build_checklist.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)


def test_every_status_json_parses_and_its_claims_are_complete():
    files = sorted((REPO / "codebase" / "methods").glob("*/status.json"))
    assert files
    for sj in files:
        s = json.loads(sj.read_text(encoding="utf-8"))
        for c in s.get("claims") or []:
            assert {"who", "task", "state", "recorded"} <= set(c), (sj.parent.name, c)
            assert c["state"] in bc.CLAIM_STATES, (sj.parent.name, c["state"])
            assert set(c.get("endpoints") or []) <= set(bc.ENDPOINTS), (sj.parent.name, c.get("endpoints"))


def test_claims_render_one_line_per_claim():
    assert bc._claims(None) == ""
    two = [{"who": "A", "github": "a1", "endpoints": ["binary", "survival"], "task": "t", "state": "进行中",
            "recorded": "2026-11-10", "where": "分支 a/x"},
           {"who": "B", "task": "u", "state": "暂停", "recorded": "2026-11-09"}]
    assert bc._claims(two) == "A（a1）｜binary、survival｜t｜进行中｜2026-11-10 登记｜分支 a/x\nB｜整行｜u｜暂停｜2026-11-09 登记"


def test_the_claims_column_follows_the_method_name_and_is_explained():
    assert bc.COLS.index("claims") == bc.COLS.index("name") + 1
    assert "claims" in bc.LABEL_ZH
    assert any(c == "claims" for c, _ in bc.LEGEND)
