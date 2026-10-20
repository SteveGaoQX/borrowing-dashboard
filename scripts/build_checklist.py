"""Assemble codebase/CHECKLIST.csv (and .xlsx when openpyxl is available) from codebase/methods/*/status.json.

One row per method folder: the method and its key papers (codebase/PAPERS.json), Yao Zhao's four status columns
(codebase links, local status, confirm status, simulation validation status), validation per endpoint, where the method
already runs in Steve's own research projects, then the details (chosen code, evidence, gaps, TODOs). Parked rows are
appended from codebase/parked/README.md with scope = parked. The xlsx has three sheets: Checklist, Legend, Tasks; it is
the file imported into the shared Google Sheet "Borrowing method comparison" (codebase/README.md, "Shared copy").
Re-run after any status.json change:

    uv run --with openpyxl python3 scripts/build_checklist.py
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
METHODS = REPO / "codebase" / "methods"
PARKED = REPO / "codebase" / "parked" / "README.md"
PAPERS = REPO / "codebase" / "PAPERS.json"
OUT_CSV = REPO / "codebase" / "CHECKLIST.csv"
OUT_XLSX = REPO / "codebase" / "CHECKLIST.xlsx"

# reading order: what the method is -> its paper -> Yao Zhao's four columns -> our own evidence -> details
COLS = ["row_id", "scope", "name", "key_paper", "key_paper_citation", "key_paper_link", "other_papers",
        "code_availability", "codebase_links",
        "local_status", "confirm_status", "simulation_validation_status",
        "validation_by_endpoint", "own_project_use",
        "endpoints_in_scope", "method_id", "chosen", "chosen_reason", "local_path", "folder",
        "confirm_where", "confirm_date", "confirm_summary", "validation_evidence",
        "metadata_status", "hyperparams_status", "endpoint_gaps", "todos",
        "notes", "updated", "updated_by"]

LEGEND = [
    ("row_id", "Row of the verified review table (stat_ai/borrowing_review/borrowing_methods_table.md): A = outcome-only borrowing priors, B = covariate-aware / hybrid-control methods"),
    ("scope", "kept = in version one of the platform; parked = dropped for now (codebase/parked/README.md says why and when to reopen)"),
    ("name", "Method"),
    ("key_paper", "Title of the paper that defines the method (hyperlinked to the DOI)"),
    ("key_paper_citation", "First author, year, journal, volume and pages of the key paper"),
    ("key_paper_link", "DOI (or arXiv) link of the key paper"),
    ("other_papers", "Further papers for the same row (extensions, other endpoints, software papers)"),
    ("code_availability", "Kinds of code that exist for the method: CRAN, GitHub package, authors' scripts, journal supplement, in-house (ours)"),
    ("codebase_links", "Yao Zhao column 1. Up to three code bases, official / most used first: name (kind, version): link"),
    ("local_status", "Yao Zhao column 2. saved = the code is in our repository (codebase/packages snapshot, engines/, or codebase/methods/<row>/code with a SOURCE note); not saved = it is not"),
    ("confirm_status", "Yao Zhao column 3. codebase confirmed = the chosen code ran on a small example (smoke test) on our machines; needs CmdStan = it needs CmdStan or another compile step that Steve's Mac does not have, so it has not run yet (Rockfish or any computer with CmdStan can confirm it); not checked = nothing to run or not run"),
    ("simulation_validation_status", "Yao Zhao column 4. validated = every endpoint that has code anywhere has a documented check: (a) the engines test-suite against a closed form, a second implementation or a published example; (b) the official package (the method authors' or the reference implementation) called in the standard way in one of our completed studies (WOW, T-RECS, multi_type); or (c) an in-house implementation checked against an independent implementation, the authors' code, a closed form or a published table, with the numbers recorded in the repository (smoke_result.json, MDS-1, own_projects/evidence). partially validated = true for some of those endpoints only; not validated = none (agreement between implementations without a reference, or runs without a check, do not count). Endpoints with no code anywhere are gaps, not validation failures. Round 2 turns every check into a re-runnable runs/<k>/ folder (Yao's task 4)"),
    ("validation_by_endpoint", "The same verdict endpoint by endpoint, with the kind of evidence: validated (check) / validated (package) / used, unchecked / used, flagged / defect found / not run (code exists, we have not run it) / no code (no implementation anywhere)"),
    ("own_project_use", "Where the method already runs in our own research code on Rockfish (~/research_project): WAIC_gated = WOW paper (Biometrics R1), RWD_survival = T-RECS survival paper, multi_type_data = Type I / II survival borrowing; endpoints; scale; strength of the correctness evidence (STRONG / MODERATE / WEAK)"),
    ("endpoints_in_scope", "Endpoints the platform will offer for the method in version one"),
    ("method_id", "Identifier in the platform register (src/dynborrow/register/methods.yaml), if registered"),
    ("chosen", "The one implementation kept after round 1 (round 2 re-checks the choice)"),
    ("chosen_reason", "Why that implementation"),
    ("local_path", "Where the chosen code sits in the repository"),
    ("folder", "Method folder: README (candidates, how to run), status.json, smoke_test.R, METADATA.md, HYPERPARAMS.md, runs/"),
    ("confirm_where / confirm_date / confirm_summary", "Machine, date and numbers of the last smoke test"),
    ("validation_evidence", "What the validation verdict rests on, with file paths"),
    ("metadata_status / hyperparams_status", "Yao Zhao tasks 2 and 3: draft = written by the round-1 agents, not yet reviewed"),
    ("endpoint_gaps", "What is missing per endpoint"),
    ("todos", "Next steps, first one first"),
]


def _links(items: list[dict] | None) -> str:
    out = []
    for l in items or []:
        if not isinstance(l, dict):
            out.append(str(l)); continue
        kind = l.get("kind", ""); ver = l.get("version", "")
        tag = ", ".join(x for x in (kind, ver) if x)
        out.append(f"{l.get('name', '?')}" + (f" ({tag})" if tag else "") + (f": {l.get('url')}" if l.get("url") else ""))
    return " | ".join(out)


KIND_LABEL = [("cran", "CRAN"), ("github", "GitHub package"), ("authors", "authors' scripts"), ("supplement", "journal supplement"), ("in-house", "in-house (ours)")]


def _availability(items: list[dict] | None, own: list | None = None) -> str:
    kinds = [str(l.get("kind", "")).lower() for l in items or [] if isinstance(l, dict)]
    labels = [lab for key, lab in KIND_LABEL if any(key in k for k in kinds)]
    if own and "in-house (ours)" not in labels:
        labels.append("in-house (ours)")
    return " + ".join(labels) if labels else "none found"


def _gaps(g) -> str:
    if isinstance(g, dict):
        return " | ".join(f"{k}: {v}" for k, v in g.items())
    return " | ".join(map(str, g or []))


def _by_endpoint(v) -> str:
    """{"binary": "validated: ...", "continuous": "...", "survival": "..."} -> "binary: validated | continuous: ... | survival: ..." """
    if not v:
        return ""
    if isinstance(v, dict):
        return " | ".join(f"{k}: {str(x).split(':')[0].strip()}" for k, x in v.items())
    return str(v)


def _own_use(v) -> str:
    """[{project, file, endpoints, scale, verdict}, ...] -> "WAIC_gated (binary, continuous; 1.64M datasets; STRONG) | ..." """
    if not v:
        return ""
    out = []
    for u in v if isinstance(v, list) else [v]:
        if not isinstance(u, dict):
            out.append(str(u)); continue
        bits = [", ".join(u.get("endpoints") or []), u.get("scale", ""), u.get("verdict", "")]
        out.append(f"{u.get('project', '?')} ({'; '.join(b for b in bits if b)})")
    return " | ".join(out)


def _papers() -> dict:
    return json.loads(PAPERS.read_text()).get("rows", {}) if PAPERS.is_file() else {}


def _paper_cols(rid: str, papers: dict) -> dict:
    ps = papers.get(rid) or []
    if not ps:
        return {}
    k = ps[0]
    return {"key_paper": k.get("title", ""), "key_paper_citation": k.get("citation", ""), "key_paper_link": k.get("url", ""),
            "other_papers": " | ".join(f"{p.get('citation', '')}: {p.get('url', '')}" for p in ps[1:])}


def _row_key(rid: str) -> tuple:
    m = re.match(r"([AB])(\d+)([a-z]?)", rid or "")
    return (m.group(1), int(m.group(2)), m.group(3)) if m else ("Z", 999, rid)


def method_rows() -> list[dict]:
    rows = []
    for folder in sorted(p for p in METHODS.iterdir() if p.is_dir()) if METHODS.is_dir() else []:
        sj = folder / "status.json"
        if not sj.is_file():
            rows.append({"row_id": folder.name.split("_")[0], "scope": "kept", "folder": f"codebase/methods/{folder.name}",
                         "notes": "status.json missing (round 1 not finished)", "confirm_status": "not checked", "local_status": "not saved",
                         "simulation_validation_status": "not validated"})
            continue
        try:
            s = json.loads(sj.read_text())
        except json.JSONDecodeError as e:
            rows.append({"row_id": folder.name.split("_")[0], "scope": "kept", "folder": f"codebase/methods/{folder.name}", "notes": f"status.json invalid: {e}"})
            continue
        ce = s.get("confirm_evidence") or {}
        rows.append({
            "row_id": s.get("row_id", folder.name.split("_")[0]), "scope": "kept", "method_id": s.get("method_id") or "",
            "name": s.get("name", ""), "folder": f"codebase/methods/{folder.name}",
            "endpoints_in_scope": ", ".join(s.get("endpoints_in_scope") or []),
            "code_availability": _availability(s.get("codebase_links"), s.get("own_project_use")),
            "codebase_links": _links(s.get("codebase_links")), "chosen": s.get("chosen", ""), "chosen_reason": s.get("chosen_reason", ""),
            "local_status": s.get("local_status", ""), "local_path": s.get("local_path", ""),
            "confirm_status": s.get("confirm_status", ""), "confirm_where": ce.get("where", ""), "confirm_date": ce.get("date", ""),
            "confirm_summary": ce.get("summary", ""),
            "simulation_validation_status": s.get("simulation_validation_status", ""),
            "validation_by_endpoint": _by_endpoint(s.get("validation_by_endpoint")),
            "validation_evidence": s.get("validation_evidence", ""),
            "own_project_use": _own_use(s.get("own_project_use")),
            "metadata_status": s.get("metadata_status", ""), "hyperparams_status": s.get("hyperparams_status", ""),
            "endpoint_gaps": _gaps(s.get("endpoint_gaps")), "todos": " | ".join(s.get("todos") or []),
            "notes": s.get("notes", ""), "updated": s.get("updated", ""), "updated_by": s.get("updated_by", ""),
        })
    return rows


def parked_rows() -> list[dict]:
    if not PARKED.is_file():
        return []
    rows = []
    for line in PARKED.read_text().splitlines():
        if not line.startswith("| ") or line.startswith("| Row") or line.startswith("|---"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 5:
            continue
        rid, name, why, code, reopen = cells[:5]
        held = "packages/" in code or "papers/" in code
        rows.append({"row_id": rid, "scope": "parked", "name": name, "folder": "codebase/parked/README.md",
                     "code_availability": "see local_path" if held else "none found",
                     "local_status": "saved" if "packages/" in code else "not saved", "local_path": code,
                     "confirm_status": "not checked", "simulation_validation_status": "not validated",
                     "notes": f"parked: {why}. Reopen when: {reopen}"})
    return rows


def main() -> int:
    papers = _papers()
    rows = method_rows() + parked_rows()
    for r in rows:
        r.update(_paper_cols(r.get("row_id", ""), papers))
    rows.sort(key=lambda r: _row_key(r.get("row_id", "")))
    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})
    print(f"{OUT_CSV}: {len(rows)} rows ({sum(r['scope'] == 'kept' for r in rows)} kept, {sum(r['scope'] == 'parked' for r in rows)} parked)")
    try:
        import openpyxl
        from openpyxl.styles import Alignment, Font, PatternFill
    except ImportError:
        print("openpyxl not available: CHECKLIST.xlsx not written (run with: uv run --with openpyxl python3 scripts/build_checklist.py)")
        return 0
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Checklist"
    ws.append(COLS)
    for r in rows:
        ws.append([r.get(c, "") for c in COLS])
    fill = {"codebase confirmed": "C6EFCE", "saved": "C6EFCE", "validated": "C6EFCE", "partially validated": "FFEB9C", "needs CmdStan": "FFEB9C",
            "not checked": "FFC7CE", "not saved": "FFC7CE", "not validated": "FFC7CE", "draft": "FFEB9C", "reviewed": "C6EFCE", "missing": "FFC7CE"}
    status_cols = {COLS.index(c) + 1 for c in ("local_status", "confirm_status", "simulation_validation_status", "metadata_status", "hyperparams_status")}
    paper_col, link_col = COLS.index("key_paper") + 1, COLS.index("key_paper_link") + 1
    for cell in ws[1]:
        cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
            if cell.column in status_cols and str(cell.value) in fill:
                cell.fill = PatternFill("solid", fgColor=fill[str(cell.value)])
        url = row[link_col - 1].value
        if url and row[paper_col - 1].value:
            row[paper_col - 1].hyperlink = url
            row[paper_col - 1].font = Font(color="1155CC", underline="single")
        if row[COLS.index("scope")].value == "parked":
            for cell in row:
                if cell.column not in status_cols:
                    cell.font = Font(color="777777")
    widths = {"row_id": 7, "scope": 8, "name": 30, "key_paper": 44, "key_paper_citation": 30, "key_paper_link": 22, "other_papers": 40,
              "code_availability": 24, "codebase_links": 60, "local_status": 12, "confirm_status": 16, "simulation_validation_status": 18,
              "validation_by_endpoint": 34, "own_project_use": 50, "method_id": 16, "chosen": 34, "chosen_reason": 40, "local_path": 34,
              "folder": 30, "confirm_summary": 40, "validation_evidence": 50, "endpoint_gaps": 40, "todos": 60, "notes": 40}
    for i, c in enumerate(COLS, start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = widths.get(c, 16)
    ws.freeze_panes = "D2"
    ws.auto_filter.ref = ws.dimensions
    # Legend: what every column means (the sheet replaces the old shared table, so readers need the definitions)
    wsl = wb.create_sheet("Legend")
    wsl.append(["Column", "Meaning"])
    for c, m in LEGEND:
        wsl.append([c, m])
    for cell in wsl[1]:
        cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
    for row in wsl.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
    wsl.column_dimensions["A"].width = 34; wsl.column_dimensions["B"].width = 120
    # Tasks: Yao Zhao's six tasks and where each lives (from codebase/README.md)
    ws2 = wb.create_sheet("Tasks")
    ws2.append(["No.", "Task", "Where it lives", "Status column"])
    for row in [
        (1, "Organize code for each method", "codebase/packages/<pkg>/ + codebase/methods/<row>/README.md + smoke_test.R", "codebase_links, local_status, confirm_status"),
        (2, "Document method metadata", "codebase/methods/<row>/METADATA.md", "metadata_status"),
        (3, "Document model hyperparameter guides", "codebase/methods/<row>/HYPERPARAMS.md", "hyperparams_status"),
        (4, "3-5 validated reproducible runs per method", "codebase/methods/<row>/runs/", "simulation_validation_status"),
        (5, "MCP tools and skills; agentic calling test", "src/dynborrow/agent/, engines/ adapters", "-"),
        (6, "Dynamic borrowing agentic flow", "src/dynborrow/agent/orchestrator.py", "-")]:
        ws2.append(list(row))
    for cell in ws2[1]:
        cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
    for col, wdt in zip("ABCD", (6, 44, 70, 44)):
        ws2.column_dimensions[col].width = wdt
    wb.save(OUT_XLSX)
    print(f"{OUT_XLSX} written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
