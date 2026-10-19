"""Assemble codebase/CHECKLIST.csv (and .xlsx when openpyxl is available) from codebase/methods/*/status.json.

One row per method folder, with Yao Zhao's four status columns (codebase links, local status, confirm status,
simulation validation status) plus the task-2/3 document statuses, endpoint gaps and TODOs; parked rows are appended
from codebase/parked/README.md's table with scope = parked. Re-run after any status.json changes:

    python3 scripts/build_checklist.py            # or: uv run --with openpyxl python3 scripts/build_checklist.py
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
OUT_CSV = REPO / "codebase" / "CHECKLIST.csv"
OUT_XLSX = REPO / "codebase" / "CHECKLIST.xlsx"

COLS = ["row_id", "scope", "method_id", "name", "folder", "endpoints_in_scope", "codebase_links", "chosen", "chosen_reason",
        "local_status", "local_path", "confirm_status", "confirm_where", "confirm_date", "confirm_summary",
        "simulation_validation_status", "validation_evidence", "metadata_status", "hyperparams_status", "endpoint_gaps", "todos",
        "notes", "updated", "updated_by"]


def _links(items: list[dict] | None) -> str:
    out = []
    for l in items or []:
        if not isinstance(l, dict):
            out.append(str(l)); continue
        kind = l.get("kind", ""); ver = l.get("version", "")
        tag = ", ".join(x for x in (kind, ver) if x)
        out.append(f"{l.get('name', '?')}" + (f" ({tag})" if tag else "") + (f": {l.get('url')}" if l.get("url") else ""))
    return " | ".join(out)


def _gaps(g) -> str:
    if isinstance(g, dict):
        return " | ".join(f"{k}: {v}" for k, v in g.items())
    return " | ".join(map(str, g or []))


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
            "codebase_links": _links(s.get("codebase_links")), "chosen": s.get("chosen", ""), "chosen_reason": s.get("chosen_reason", ""),
            "local_status": s.get("local_status", ""), "local_path": s.get("local_path", ""),
            "confirm_status": s.get("confirm_status", ""), "confirm_where": ce.get("where", ""), "confirm_date": ce.get("date", ""),
            "confirm_summary": ce.get("summary", ""),
            "simulation_validation_status": s.get("simulation_validation_status", ""), "validation_evidence": s.get("validation_evidence", ""),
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
        rows.append({"row_id": rid, "scope": "parked", "name": name, "folder": "codebase/parked/README.md",
                     "local_status": "saved" if "packages/" in code else "not saved", "local_path": code,
                     "confirm_status": "not checked", "simulation_validation_status": "not validated",
                     "notes": f"parked: {why}. Reopen when: {reopen}"})
    return rows


def main() -> int:
    rows = method_rows() + parked_rows()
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
    fill = {"codebase confirmed": "C6EFCE", "saved": "C6EFCE", "validated": "C6EFCE", "partially validated": "FFEB9C", "needs rockfish": "FFEB9C",
            "not checked": "FFC7CE", "not saved": "FFC7CE", "not validated": "FFC7CE", "draft": "FFEB9C", "reviewed": "C6EFCE", "missing": "FFC7CE"}
    status_cols = {COLS.index(c) + 1 for c in ("local_status", "confirm_status", "simulation_validation_status", "metadata_status", "hyperparams_status")}
    for cell in ws[1]:
        cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="DDDDDD")
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
            if cell.column in status_cols and str(cell.value) in fill:
                cell.fill = PatternFill("solid", fgColor=fill[str(cell.value)])
    widths = {"row_id": 7, "scope": 7, "method_id": 14, "name": 28, "folder": 30, "codebase_links": 60, "chosen_reason": 40, "confirm_summary": 40,
              "validation_evidence": 50, "endpoint_gaps": 40, "todos": 60, "notes": 40}
    for i, c in enumerate(COLS, start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = widths.get(c, 16)
    ws.freeze_panes = "C2"
    # second sheet: Yao Zhao's six tasks and where each lives (from codebase/README.md)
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
    wb.save(OUT_XLSX)
    print(f"{OUT_XLSX} written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
