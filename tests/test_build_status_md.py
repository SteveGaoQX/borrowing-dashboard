"""scripts/build_status_md.py: the short status table that .github/workflows/status.yml publishes on the `status` branch
after every push to main. One row per method folder, the status words per endpoint without the evidence text."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
_spec = importlib.util.spec_from_file_location("build_status_md", REPO / "scripts" / "build_status_md.py")
bs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bs)


def test_label_keeps_only_the_status_words():
    assert bs.label("validated (check): runs/1 agrees to 1e-10") == "validated (check)"
    assert bs.label("validated (check + package): engine equals SAMprior") == "validated (check + package)"
    assert bs.label("used, flagged: only one replicate") == "used, flagged"
    assert bs.label("defect found: StudyPrior fails under conflict") == "defect found"
    assert bs.label("validated (check), development-mode prototype: ...") == "validated (check)"


def test_every_method_folder_has_one_row_and_cells_do_not_break_the_table():
    text = bs.render("0" * 40)
    folders = sorted(p.name for p in (REPO / "codebase" / "methods").iterdir() if (p / "status.json").is_file())
    for name in folders:
        assert f"/codebase/methods/{name})" in text, name
    header = next(line for line in text.splitlines() if line.startswith("| 编号 |"))
    n_cols = header.count("|")
    rows = [line for line in text.splitlines() if line.startswith("| [")]
    assert len(rows) == len(folders)
    for line in rows:
        assert line.replace("\\|", "").count("|") == n_cols, line[:80]
    assert "`0000000`" in text


def test_open_pull_requests_are_the_claims():
    prs = [{"number": 7, "title": "A3a: something", "author": {"login": "someone"}, "url": "https://example/7", "isDraft": True,
            "files": [{"path": "codebase/methods/A3a_eb_pp/README.md"}, {"path": "engines/R/30_engine_eb_pp.R"}]},
           {"number": 8, "title": "engine only", "author": {"login": "other"}, "url": "https://example/8", "isDraft": False,
            "files": [{"path": "engines/R/90_run.R"}]}]
    by, other = bs.bc.prs_by_folder(prs)
    assert [p["number"] for p in by["A3a_eb_pp"]] == [7] and [p["number"] for p in other] == [8]
    text = bs.render(None, prs)
    row = next(line for line in text.splitlines() if "/codebase/methods/A3a_eb_pp)" in line)
    assert "someone [#7](https://example/7)（草稿）" in row
    assert "other [#8](https://example/8)：engine only" in text


def test_a_pull_request_that_adds_a_new_method_folder_is_still_listed():
    prs = [{"number": 9, "title": "C1: a new method", "author": {"login": "newcomer"}, "url": "https://example/9", "isDraft": True,
            "files": [{"path": "codebase/methods/C1_new_method/README.md"}]}]
    text = bs.render(None, prs)
    assert "newcomer [#9](https://example/9)（草稿）：C1: a new method（新文件夹 C1_new_method）" in text


def test_open_pull_requests_go_into_the_checklist_claims_column():
    rows = [{"folder": "codebase/methods/A3a_eb_pp", "claims": "Jiayue｜continuous｜something｜进行中"},
            {"folder": "codebase/methods/B2_pscl", "claims": ""}, {"folder": "codebase/parked/README.md"}]
    prs = [{"number": 7, "title": "A3a: closed form", "author": {"login": "zjy3535"}, "url": "u", "isDraft": False,
            "files": [{"path": "codebase/methods/A3a_eb_pp/code/x.R"}]}]
    bs.bc.add_pr_claims(rows, prs)
    assert rows[0]["claims"] == "zjy3535｜PR #7｜A3a: closed form\nJiayue｜continuous｜something｜进行中"
    assert rows[1]["claims"] == "" and "claims" not in rows[2]


def test_a_row_shows_every_register_entry_that_names_it():
    text = bs.render(None)
    row = next(line for line in text.splitlines() if "/codebase/methods/A7_bhm_exnex)" in line)
    assert "SURV_EXNEX" in row and "BHM_EXNEX" in row


def test_a_renamed_file_claims_its_old_folder_too():
    spec = importlib.util.spec_from_file_location("open_prs", REPO / "scripts" / "open_prs.py")
    op = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(op)
    paths = op.paths_from_tsv("codebase/methods/B6_x/new.R\tcodebase/methods/B2_y/old.R\nREADME.md\t\n")
    assert paths == ["codebase/methods/B6_x/new.R", "codebase/methods/B2_y/old.R", "README.md"]
    by, _ = bs.bc.prs_by_folder([{"number": 1, "files": [{"path": p} for p in paths]}])
    assert set(by) == {"B6_x", "B2_y"}

