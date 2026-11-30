"""scripts/build_checklist.py: the shared checklist is built from codebase/methods/*/status.json, which contributors edit
by hand (CONTRIBUTING.md); the claims column (谁在做) has to stay well formed so that nobody takes work that is claimed."""
from __future__ import annotations

import importlib.util
import json
import re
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
        assert isinstance(s.get("claims", []), list), sj.parent.name
        for c in s.get("claims") or []:
            assert isinstance(c, dict), (sj.parent.name, c)
            for key in ("who", "task", "recorded"):
                assert isinstance(c.get(key), str) and c[key].strip(), (sj.parent.name, key, c)
            assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", c["recorded"]), (sj.parent.name, c["recorded"])
            assert c.get("state") in bc.CLAIM_STATES, (sj.parent.name, c.get("state"))
            eps = c.get("endpoints", [])
            assert isinstance(eps, list) and set(eps) <= set(bc.ENDPOINTS), (sj.parent.name, eps)


def test_claims_render_one_line_per_claim():
    assert bc._claims(None) == ""
    two = [{"who": "A", "github": "a1", "endpoints": ["binary", "survival"], "task": "t", "state": "进行中",
            "recorded": "2026-11-10", "where": "分支 a/x"},
           {"who": "B", "task": "u", "state": "暂停", "recorded": "2026-11-09"}]
    assert bc._claims(two) == "A（a1）｜binary、survival｜t｜进行中｜2026-11-10 登记｜分支 a/x\nB｜整行｜u｜暂停｜2026-11-09 登记"
    # a malformed entry still shows up instead of breaking the build (the test above keeps the files well formed)
    assert bc._claims(["自由文本", {"task": "t", "state": "暂停"}]) == "自由文本\n?｜整行｜t｜暂停"


def test_the_claims_column_follows_the_method_name_and_is_explained():
    assert bc.COLS.index("claims") == bc.COLS.index("name") + 1
    assert "claims" in bc.LABEL_ZH
    assert any(c == "claims" for c, _ in bc.LEGEND)


def test_the_english_validation_summary_sits_next_to_the_status_words_and_is_explained():
    assert bc.COLS.index("validation_summary_en") == bc.COLS.index("validation_by_endpoint") + 1
    assert "validation_summary_en" in bc.LABEL_ZH and "validation_summary_en" in bc.WIDTHS
    assert any(c == "validation_summary_en" for c, _ in bc.LEGEND)
    v = {"survival": "  Matches the\nclosed form.  ", "binary": "Agrees with X.", "count": "not shown", "continuous": " "}
    assert bc._summary_en(v) == "binary: Agrees with X.\nsurvival: Matches the closed form."
    assert bc._summary_en(None) == "" and bc._summary_en({}) == ""
    assert bc._by_endpoint({"continuous": "validated (check): a", "binary": "no code: b"}) == "binary: no code\ncontinuous: validated (check)"


def test_every_english_summary_belongs_to_an_endpoint_of_the_same_file():
    """validation_summary_en (Studio's method list) has one short sentence per endpoint of validation_by_endpoint: an endpoint
    added or removed there has to be added or removed here too (CONTRIBUTING.md). A file may still lack the field."""
    for sj in sorted((REPO / "codebase" / "methods").glob("*/status.json")):
        s = json.loads(sj.read_text(encoding="utf-8"))
        en = s.get("validation_summary_en")
        if en is None:
            continue
        vb = s.get("validation_by_endpoint") or {}
        assert isinstance(en, dict) and set(en) == set(vb), (sj.parent.name, sorted(en), sorted(vb))
        for ep, text in en.items():
            assert isinstance(text, str) and text.strip(), (sj.parent.name, ep)
            assert len(text.split()) <= 30, (sj.parent.name, ep, len(text.split()))
            assert not re.search(r"[\u4e00-\u9fff]", text), (sj.parent.name, ep, "write it in English")
