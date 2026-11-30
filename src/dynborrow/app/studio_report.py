"""The editable method appendix of a Studio run (Word, python-docx): the data, the decision rule and the test results,
each method with its version, engine, prior and settings, the checks, the results in the page's row order and the
decision record. Every number is copied from what the page shows (the data check, the engine results, the panels);
nothing is computed here."""
from __future__ import annotations

import datetime as dt
import io

from ..screening import ANCHORS
from . import studio_panels as P
from . import studio_support as S


def _table(doc, header: list[str], rows: list[list[str]]):
    t = doc.add_table(rows=1, cols=len(header))
    t.style = "Table Grid"
    for cell, text in zip(t.rows[0].cells, header):
        cell.text = text
        for r in cell.paragraphs[0].runs:
            r.bold = True
    for row in rows:
        cells = t.add_row().cells
        for cell, text in zip(cells, row):
            cell.text = "" if text is None else str(text)
    return t


def _external_size(hist: list[dict]) -> str:
    """'3 studies, 470 controls'; a study given without its size is said so, never counted as zero."""
    known = [h["n"] for h in hist if h.get("n")]
    head = f"{len(hist)} stud{'y' if len(hist) == 1 else 'ies'}"
    if len(known) == len(hist):
        return f"{head}, {sum(known)} controls"
    return f"{head}; size not given for {len(hist) - len(known)}" + (f", {sum(known)} controls in the others" if known else "")


def _num(x, d=3, signed=False) -> str:
    if x is None:
        return "—"
    return f"{x:+.{d}f}" if signed else f"{x:.{d}f}"


def method_appendix(*, dataset: dict, label: str, check: dict | None, plan: dict, rule: dict | None, test: dict | None,
                    effect: dict | None, control: dict | None, checks: list[dict], rows: list[dict], results: list[dict],
                    decisions: list[dict], run_id: str, register=None, parameter_rows: dict | None = None) -> bytes:
    from docx import Document  # python-docx (pinned in uv.lock)

    doc = Document()
    doc.add_heading("Borrowing analysis: method appendix", 0)
    doc.add_paragraph(f"Run {run_id} · data: {S.external_words(dataset.get('title') or label)} · written "
                      f"{dt.datetime.now().astimezone().strftime('%Y-%m-%d %H:%M %Z')} by Borrowing Studio. "
                      "Numbers are copied from the engine results of this run; edit the text as your SAP or report needs.")

    # data
    doc.add_heading("Data", 1)
    ep = dataset["endpoint"]
    cur = dataset.get("current") or {}
    hist = dataset.get("historical") or []
    better = "higher" if ep.get("direction", "higher_is_better") == "higher_is_better" else "lower"
    _table(doc, ["Item", "Value"], [
        ["Outcome", f"{ep.get('name', '')} ({ep['type']}; {better} is better)"],
        ["Current trial", f"{(cur.get('treatment') or {}).get('n')} treated, {(cur.get('control') or {}).get('n')} controls"],
        ["External controls", _external_size(hist)]])
    ck = check or {}
    for key, title in (("cov", "Covariates (before any weighting)"), ("outcome", "Outcome of the control arms")):
        part = ck.get(key)
        doc.add_paragraph(title, style="Heading 3")
        if not part:
            doc.add_paragraph("Not available for these data." if key == "cov" else "No external controls to compare.")
            continue
        doc.add_paragraph(part["headline"])
        _table(doc, ["", "Value", "Detail"], [[t["label"], t["value"], t.get("sub") or ""] for t in part["tiles"]])
        for n in part.get("notes") or []:
            doc.add_paragraph(n, style="List Bullet")

    # decision rule and test results (no primary analysis: every method against the same rule)
    doc.add_heading("Decision rule and test results", 1)
    if rule:
        dr = rule.get("decision_rule") or {}
        h = S.hypothesis(dr) if dr.get("quantity") else {"event": dr.get("event") or "benefit", "null": dr.get("null") or ""}
        doc.add_paragraph(f"{h['null']} Reject H₀ if P({h['event']} | data) > {dr.get('bayesian_probability_above')} (Bayesian) "
                          f"or one-sided p < {dr.get('frequentist_one_sided_p_below')} (frequentist). Approved by "
                          f"{rule.get('approved_by', '')} on {str(rule.get('approved_at', ''))[:16].replace('T', ' ')}.")
    if test:
        doc.add_paragraph(test["sentence"])

    # methods
    doc.add_heading("Methods", 1)
    res = {r["config_id"]: r for r in results}
    for c in P.ordered(rows):
        r = res.get(c["config_id"]) or {}
        eng = r.get("engine") or {}
        pv = (r.get("provenance") or {}).get("package_versions") or {}
        pkg = eng.get("package")
        doc.add_paragraph(S.method_name(c["method_id"], register), style="Heading 3")
        b = r.get("borrowing") or {}
        lines = [f"Version {r.get('method_version') or '—'}.",
                 "Engine: " + (" · ".join(x for x in (pkg, eng.get("function")) if x) or "—")
                 + (f" (package {pkg} {pv[pkg]})." if pkg and pv.get(pkg) else "."),
                 ("Prior: " + S.external_words(b["prior_description"])) if b.get("prior_description") else None,
                 ("Weight: " + S.external_words(S.weight_words(b.get("weight")))) if S.weight_words(b.get("weight")) else None,
                 None if c["method_id"] in ANCHORS else ("How it borrows: " + S.method_how(c["method_id"]))]
        for line in lines:
            if line:
                doc.add_paragraph(line)
        prow = (parameter_rows or {}).get(c["config_id"]) or []
        if prow:
            _table(doc, ["Setting", "Used", "Default"], [[x["param"], x["value"], x["default"]] for x in prow])

    # checks
    doc.add_heading("Checks", 1)
    _table(doc, ["Check", "Status", "Detail"], [[c["name"], c["status"], " ".join([c["line"]] + [i for i in c["items"] if i not in c["line"]])]
                                               for c in checks])

    # results: the three panels of the page as tables, in the page's row order
    doc.add_heading("Results", 1)
    tr = {x["config_id"]: x for x in (test or {}).get("rows", [])}
    cr = {x["config_id"]: x for x in (control or {}).get("rows", [])}
    er = {x["config_id"]: x for x in (effect or {}).get("rows", [])}
    order = [r["config_id"] for r in P.ordered(rows)]
    if control and control.get("sentence"):
        doc.add_paragraph(control["sentence"])
    if effect and effect.get("sentence"):
        doc.add_paragraph(effect["sentence"])
    _table(doc, ["Method", "Evidence", "Rejects H₀", "Control, 95% interval", "Effect, 95% interval", "Width vs no borrowing"], [
        [(tr.get(c) or er.get(c) or {}).get("name", c), (tr.get(c) or {}).get("text", "—"),
         {True: "yes", False: "no"}.get((tr.get(c) or {}).get("rejects"), "—"), (cr.get(c) or {}).get("text", "—"),
         (er.get(c) or {}).get("text", "—"), (er.get(c) or {}).get("width", "—")] for c in order])

    # decisions
    doc.add_heading("Decision record", 1)
    if not decisions:
        doc.add_paragraph("No decision recorded yet.")
    for e in decisions:
        doc.add_paragraph(f"{e['time'][:16].replace('T', ' ')} · {e['recorder']}: {e['adopted_conclusion']['words']}"
                          + (f" (test results: {e['test_results']})" if e.get("test_results") else ""), style="List Bullet")
        if e.get("reason"):
            doc.add_paragraph("Reason: " + e["reason"])
        if e.get("note"):
            doc.add_paragraph("Note: " + e["note"])
    buf = io.BytesIO()
    doc.save(buf)
    return buf.getvalue()
