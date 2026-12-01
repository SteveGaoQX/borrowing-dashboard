"""Tidying an uploaded table that the template reader refuses (Steve 2026-12-01: "都做").

The assistant reads the table's column names, its first rows and the distinct words of its text columns, together with
the reader's problems, and proposes a plan made only of the steps below. It never writes code and never sees the full
table. The program applies the steps here, one by one, each checked; the result then goes through the same template
reader and checks as any upload (``ingest.dataset_from_table``), and the analyst sees the tidied table and every change
before it is used. Nothing here guesses a number: a percentage becomes a count only when the count it gives is a whole
number within the percentage's own rounding, otherwise the step fails.

Steps (``op``):
- ``rename``: column ``column`` gets the name ``to``.
- ``map_values``: in column ``column`` each cell equal to a ``from`` word (whole cell, case and surrounding spaces
  ignored) becomes its ``to`` word; other cells stay as they are.
- ``add_column``: a new column ``to`` with the same value ``value`` in every row.
- ``drop_columns``: the columns in ``columns`` are removed.
- ``drop_rows``: rows whose column ``column`` holds one of ``values`` are removed (a total line, for example).
- ``flip_01``: in column ``column`` 1 becomes 0 and 0 becomes 1 (a censoring flag turned into an event flag); every cell
  must be 0 or 1.
- ``share_to_count``: column ``to`` = column ``column`` (a percentage when ``scale`` is 100, a proportion when 1) times
  column ``n_column``, divided by ``scale``; it must come out a whole number within the share's rounding.
- ``wide_to_long``: a table with the arms side by side becomes one row per arm. ``columns`` are copied to every new row;
  each entry of ``arms`` names the arm (treatment or control) and which column holds its n, events, mean and sd. An arm
  whose cells are all empty in a row gives no row (a historical study with only a control arm).
"""
from __future__ import annotations

import io
import re
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, InvalidOperation
from typing import Any

import pandas as pd

from . import ingest

MAX_STEPS = 20
SAMPLE_ROWS = 15                # rows of the table the assistant reads
MAX_DISTINCT = 25               # distinct words shown per text column
OPS = ("rename", "map_values", "add_column", "drop_columns", "drop_rows", "flip_01", "share_to_count", "wide_to_long")
NAME = re.compile(r"[a-z][a-z0-9_]{0,40}")
FIELDS = ("n", "events", "mean", "sd")


class TidyError(ValueError):
    pass


# ---- what the assistant reads and answers ------------------------------------------------------------------------------
TIDY_INSTRUCTIONS = """You tidy one uploaded clinical-trial table so that it fits a fixed template. You do not analyse it.

The template: one current randomized trial (both arms) plus external control arms from other studies (historical data).
- One row per arm (summary counts; binary or continuous endpoint): columns study, source, arm, n, then events (binary:
  number of patients with the event, a whole number) or mean and sd (continuous).
- One row per patient (any endpoint): columns id, study, source, arm, then outcome (binary 0/1 or a number) or time and
  event (survival: event 1 = event happened, 0 = censored). Every other column is a numeric covariate.
- source is "current" (the trial being analysed) or "historical" (an external study); arm is "treatment" or "control";
  historical rows are control arms only. study labels the study (the current trial's rows share one label).

You get the column names, the first rows, the distinct words of each text column, the endpoint the analyst chose and
the problems the reader found. Answer with a plan made only of the allowed steps (see the schema), applied in order to
the whole table by the program. Rules:
- Use only what the table shows. Never invent a number, a study, an arm or a patient. If a needed fact is not in the
  table (which study is the current trial, which arm is which, what a code such as 1/2 means), set can_tidy to false and
  ask that one question in "question".
- A percentage or proportion becomes a count only with share_to_count and the table's own n column.
- A censoring indicator (1 = censored) becomes event only with flip_01, then rename.
- For a table with the arms side by side use wide_to_long; columns to copy go in "columns"; each arm lists its n and its
  events (binary) or mean and sd (continuous); leave a field "" when the table has no such column for that arm.
- If source labels are missing but the table plainly marks one study as the current trial, add them with add_column and
  map_values; otherwise ask.
- Prefer the fewest steps. Every step must change something: no empty or placeholder steps. A step that makes a new
  column (rename, add_column, share_to_count) always names it in "to".
- In "explanation" say in one or two plain sentences what the plan does.
- If "previous_attempt" is in the context, your earlier plan failed with the error given there: answer with a corrected
  whole plan for the original table.
Fields a step does not use are "" (strings), [] (lists) or 0 (scale)."""

_STEP = {
    "type": "object", "additionalProperties": False,
    "required": ["op", "column", "to", "value", "columns", "values", "mapping", "n_column", "scale", "arms"],
    "properties": {
        "op": {"enum": list(OPS)},
        "column": {"type": "string"},
        "to": {"type": "string"},
        "value": {"type": "string"},
        "columns": {"type": "array", "items": {"type": "string"}},
        "values": {"type": "array", "items": {"type": "string"}},
        "mapping": {"type": "array", "items": {"type": "object", "additionalProperties": False, "required": ["from", "to"],
                                                 "properties": {"from": {"type": "string"}, "to": {"type": "string"}}}},
        "n_column": {"type": "string"},
        "scale": {"type": "number"},
        "arms": {"type": "array", "items": {"type": "object", "additionalProperties": False,
                                              "required": ["arm", "n", "events", "mean", "sd"],
                                              "properties": {"arm": {"enum": ["treatment", "control"]}, "n": {"type": "string"},
                                                             "events": {"type": "string"}, "mean": {"type": "string"},
                                                             "sd": {"type": "string"}}}},
    },
}
TIDY_SCHEMA = {
    "type": "object", "additionalProperties": False,
    "required": ["can_tidy", "explanation", "question", "steps"],
    "properties": {
        "can_tidy": {"type": "boolean"},
        "explanation": {"type": "string"},
        "question": {"type": "string"},
        "steps": {"type": "array", "maxItems": MAX_STEPS, "items": _STEP},
    },
}


def tidy_context(df: pd.DataFrame, *, endpoint: str, problems: list[str], file_name: str | None = None) -> dict[str, Any]:
    """What the assistant reads: names, the first rows and the distinct words of text columns; never the whole table."""
    sample = df.head(SAMPLE_ROWS).astype(str).values.tolist()
    words = {}
    for c in df.columns:
        col = df[c].astype(str)
        if pd.to_numeric(col.str.replace(",", ".", regex=False), errors="coerce").notna().mean() < 0.9:
            vals = list(dict.fromkeys(v for v in col if v != ""))
            words[str(c)] = vals[:MAX_DISTINCT] + ([f"... {len(vals) - MAX_DISTINCT} more"] if len(vals) > MAX_DISTINCT else [])
    ctx = {"endpoint_chosen_by_the_analyst": endpoint, "rows_in_the_table": int(len(df)),
           "columns": [str(c) for c in df.columns], "first_rows": sample, "distinct_words_of_text_columns": words,
           "problems_found_by_the_reader": [str(p) for p in problems][:30]}
    if file_name:
        ctx["file_name"] = file_name
    return ctx


def check_reply(data: Any) -> dict[str, Any]:
    """The answer in a fixed shape; anything malformed counts as 'cannot tidy'."""
    if not isinstance(data, dict):
        return {"can_tidy": False, "explanation": "", "question": "", "steps": []}
    steps = data.get("steps") if isinstance(data.get("steps"), list) else []
    out = {"can_tidy": bool(data.get("can_tidy")) and bool(steps),
           "explanation": " ".join(str(data.get("explanation") or "").split())[:600],
           "question": " ".join(str(data.get("question") or "").split())[:600],
           "steps": steps[:MAX_STEPS]}
    return out


# ---- applying a plan ---------------------------------------------------------------------------------------------------
def apply_plan(df: pd.DataFrame, steps: list[dict]) -> tuple[pd.DataFrame, list[str]]:
    """Apply the steps in order to a copy of the table (as read: every cell text). Returns the table and one plain line per
    change. Any step that does not fit the table raises TidyError naming the step; nothing is half applied."""
    if not isinstance(steps, list) or not steps:
        raise TidyError("The plan has no steps.")
    if len(steps) > MAX_STEPS:
        raise TidyError(f"The plan has {len(steps)} steps; at most {MAX_STEPS}.")
    attrs = {k: df.attrs[k] for k in ("sep", "decimal_comma") if k in df.attrs}   # the upload's separator
    out = df.copy().reset_index(drop=True).astype(str)
    out.columns = [str(c) for c in out.columns]
    changes: list[str] = []
    for k, step in enumerate(steps, 1):
        if not isinstance(step, dict) or step.get("op") not in OPS:
            raise TidyError(f"Step {k}: not an allowed step.")
        try:
            out.attrs = attrs
            out, line = _STEPS[step["op"]](out, step)
        except TidyError as e:
            raise TidyError(f"Step {k} ({step['op']}): {e}") from None
        changes.append(line)
    out.attrs = attrs
    return out, changes


def _col(df, name, what="column") -> str:
    name = str(name or "")
    if name not in df.columns:
        raise TidyError(f"the table has no {what} {name!r}")
    return name


def _new_name(df, name) -> str:
    name = str(name or "").strip().lower()
    if not NAME.fullmatch(name):
        raise TidyError(f"{name!r} is not a usable column name (lower-case letters, digits and _)")
    if name in df.columns:
        raise TidyError(f"a column {name!r} is already there")
    return name


def _rename(df, s):
    c, to = _col(df, s.get("column")), _new_name(df, s.get("to"))
    return df.rename(columns={c: to}), f"Column {c!r} renamed to {to}."


def _map_values(df, s):
    c = _col(df, s.get("column"))
    pairs = s.get("mapping") or []
    if not pairs or not all(isinstance(p, dict) and str(p.get("from", "")).strip() for p in pairs):
        raise TidyError("no words to replace")
    lookup = {}
    for p in pairs:
        key = str(p["from"]).strip().lower()
        to = str(p.get("to", "")).strip()
        if not to:
            raise TidyError(f"{p['from']!r} would become empty")
        if key in lookup and lookup[key] != to:
            raise TidyError(f"{p['from']!r} is given two different replacements")
        lookup[key] = to
    col = df[c]
    hit = col.str.strip().str.lower().isin(lookup)
    if not hit.any():
        raise TidyError(f"none of {', '.join(repr(p['from']) for p in pairs)} appears in column {c!r}")
    df = df.copy()
    df.loc[hit, c] = col[hit].str.strip().str.lower().map(lookup)
    used = [f"{p['from']!r} → {lookup[str(p['from']).strip().lower()]}" for p in pairs
            if str(p["from"]).strip().lower() in set(col[hit].str.strip().str.lower())]
    return df, f"In column {c!r}: {', '.join(used)} ({int(hit.sum())} cells)."


def _add_column(df, s):
    to, value = _new_name(df, s.get("to")), str(s.get("value", "")).strip()
    if not value:
        raise TidyError("no value for the new column")
    df = df.copy()
    df[to] = value
    return df, f"New column {to} = {value!r} in every row."


def _drop_columns(df, s):
    cols = [_col(df, c) for c in (s.get("columns") or [])]
    if not cols:
        raise TidyError("no columns named")
    return df.drop(columns=cols), f"Columns removed: {', '.join(map(repr, cols))}."


def _drop_rows(df, s):
    c = _col(df, s.get("column"))
    vals = {str(v).strip().lower() for v in (s.get("values") or []) if str(v).strip()}
    if not vals:
        raise TidyError("no values named")
    hit = df[c].str.strip().str.lower().isin(vals)
    if not hit.any():
        raise TidyError(f"no row of column {c!r} holds {', '.join(map(repr, sorted(vals)))}")
    if hit.all():
        raise TidyError("it would remove every row")
    return df[~hit].reset_index(drop=True), f"Rows removed where {c!r} is {', '.join(map(repr, sorted(vals)))} ({int(hit.sum())} rows)."


def _flip_01(df, s):
    c = _col(df, s.get("column"))
    col = df[c].str.strip()
    zero_one = r"[01](\.0+)?" if df.attrs.get("sep") != ";" else r"[01]([.,]0+)?"   # a decimal comma only where the
    def bit(v):              # reader reads one: 0, 1, 0.0, 1.0 (1,0 in a semicolon file); '1,000' is never a 1
        return int(v[0]) if re.fullmatch(zero_one, v) else None
    bits = col.map(bit)
    bad = sorted(set(col[bits.isna()]))
    if bad:
        raise TidyError(f"column {c!r} has values other than 0 and 1 ({', '.join(map(repr, bad[:5]))})")
    df = df.copy()
    df[c] = bits.map({0: "1", 1: "0"})
    return df, f"Column {c!r}: 0 and 1 swapped."


def _last_place(share: Decimal) -> int:
    """The power of ten of the share's last written digit: '40.5' -1, '50' 0, '1e1' 1 (written to the tens)."""
    return share.as_tuple().exponent


def _share_to_count(df, s):
    c, nc = _col(df, s.get("column")), _col(df, s.get("n_column"), "n column")
    to = str(s.get("to") or "").strip().lower()
    if to in df.columns:
        raise TidyError(f"a column {to!r} is already there")
    to = _new_name(df, to)
    scale = s.get("scale")
    if scale not in (1, 100, 1.0, 100.0):
        raise TidyError("scale must be 100 (a percentage) or 1 (a proportion)")
    # does the table write decimal commas? Any cell outside the template's label columns that reads as one (a share
    # such as '50,00 %' included) says yes; when unsure, a count with a comma is refused rather than read as a thousand
    labels = {t for t in ingest.BASE + ("id",)} | {a for t in ingest.BASE + ("id",) for a in ingest.COLUMN_SYNONYMS.get(t, ())}
    cells = [df[k].str.strip().str.rstrip("%").str.strip() for k in df.columns
             if ingest._key(k) not in labels or k in (c, nc)]                 # the step's own columns always count
    decimal_commas = df.attrs.get("sep") == ";" or any(
        (v.str.fullmatch(ingest._DEC) & ~v.str.fullmatch(ingest._TH)).any() for v in cells)
    if float(scale) == 1 and df[c].str.contains("%", regex=False).any():
        raise TidyError(f"column {c!r} has % signs, so it is a percentage: scale must be 100")
    counts = []
    for i, (raw, rn) in enumerate(zip(df[c], df[nc])):
        if raw.strip() == "" and rn.strip() == "":
            counts.append("")
            continue
        try:
            share = Decimal(raw.strip().rstrip("%").strip().replace(",", "."))
            rn_text = rn.strip()               # a count: plain digits; 1,200 where commas are not decimals; 60.0 / 60,0
            if re.fullmatch(r"[1-9]\d{0,2}(,\d{3})+", rn_text):
                if decimal_commas:
                    raise TidyError(f"row {i + 2}: n {rn!r} could be one (decimal comma) or a thousand; the table "
                                    "writes decimal commas")
                rn_text = rn_text.replace(",", "")
            elif re.fullmatch(r"[1-9]\d{0,2}(\.\d{3})+", rn_text) and decimal_commas:
                raise TidyError(f"row {i + 2}: n {rn!r} could be a decimal or a number with a thousands dot; write the "
                                "count as a plain whole number")
            elif re.fullmatch(r"\d+,0+", rn_text) and decimal_commas:
                rn_text = rn_text.split(",")[0]
            elif not re.fullmatch(r"\d+(\.0+)?", rn_text):
                raise TidyError(f"row {i + 2}: n {rn!r} is not a whole number of patients written plainly")
            n = Decimal(rn_text)
        except InvalidOperation:
            raise TidyError(f"row {i + 2}: {raw!r} or {rn!r} is not a number") from None
        if n <= 0 or n != n.to_integral_value() or share < 0 or share > Decimal(scale):
            raise TidyError(f"row {i + 2}: {raw!r} of n {rn!r} is not a share of a whole number of patients")
        exact = share * n / Decimal(scale)
        bound = n * Decimal(5) * Decimal(10) ** (_last_place(share) - 1) / Decimal(scale)   # the share's own rounding
        first = max(0, int((exact - bound).to_integral_value(rounding=ROUND_CEILING)))     # the whole counts within
        last = min(int(n), int((exact + bound).to_integral_value(rounding=ROUND_FLOOR)))   # the share's rounding
        if last > first:
            raise TidyError(f"row {i + 2}: {raw!r} of {rn} could be {first} to {last} patients (the share is "
                            "rounded); give the count itself")
        if last < first:
            raise TidyError(f"row {i + 2}: {raw!r} of {rn} is {float(exact):.3f} patients, not a whole number")
        counts.append(str(first))
    df = df.copy()
    df[to] = counts
    unit = "percentage" if float(scale) == 100 else "proportion"
    return df, f"Column {to} = {c!r} ({unit}) × {nc!r}, each a whole number within the {unit}'s rounding."


def _wide_to_long(df, s):
    keep = [_col(df, c) for c in (s.get("columns") or [])]
    arms = s.get("arms") or []
    if len(arms) < 1 or len({a.get("arm") for a in arms}) != len(arms) or not all(a.get("arm") in ingest.ARMS for a in arms):
        raise TidyError("each arm (treatment, control) at most once")
    rows, used = [], set(keep)
    spec = []
    for a in arms:
        cols = {f: str(a.get(f) or "") for f in FIELDS}
        for f, cname in cols.items():
            if cname:
                _col(df, cname)
                if cname in keep:
                    raise TidyError(f"column {cname!r} is both copied and an arm's {f}")
                used.add(cname)
        if not cols["n"]:
            raise TidyError(f"the {a['arm']} arm has no n column")
        spec.append((a["arm"], {f: cname for f, cname in cols.items() if cname}))
    fields = [f for f in FIELDS if any(f in m for _, m in spec)]
    for _, r in df.iterrows():
        for arm, m in spec:
            cells = {f: r[cname].strip() for f, cname in m.items()}
            if all(v == "" for v in cells.values()):
                continue
            rows.append({**{c: r[c] for c in keep}, "arm": arm, **{f: cells.get(f, "") for f in fields}})
    if not rows:
        raise TidyError("no arm has any values")
    if "arm" in keep:
        raise TidyError("a copied column is already called arm")
    left = [c for c in df.columns if c not in used]
    out = pd.DataFrame(rows, columns=keep + ["arm"] + fields).astype(str)
    where = "; ".join(f"{arm}: " + ", ".join(f"{f} from {cname!r}" for f, cname in m.items()) for arm, m in spec)
    note = (f"Arms side by side turned into one row per arm ({len(df)} rows → {len(out)}), each value from its column: "
            f"{where}." + (f" Copied to every row: {', '.join(map(repr, keep))}." if keep else ""))
    if left:
        note += f" Columns not carried over: {', '.join(map(repr, left))}."
    return out, note


_STEPS = {"rename": _rename, "map_values": _map_values, "add_column": _add_column, "drop_columns": _drop_columns,
          "drop_rows": _drop_rows, "flip_01": _flip_01, "share_to_count": _share_to_count, "wide_to_long": _wide_to_long}


def to_csv_text(df: pd.DataFrame) -> str:
    """The table as a CSV file with the upload's own separator (semicolon, tab or comma), so its numbers are read the same
    way after tidying as before (a semicolon file's decimal commas, a tab file's undecided '1,250')."""
    sep = df.attrs.get("sep") or (";" if df.attrs.get("decimal_comma") else ",")
    return df.to_csv(index=False, sep=sep)


def propose(adapter, df: pd.DataFrame, *, endpoint: str, problems: list[str], file_name: str | None = None,
            check=None) -> dict[str, Any]:
    """Ask the assistant for a plan and apply it; when the plan does not fit the table, ask once more with the error. Then
    read the tidied table with `check` (the template reader; it raises ingest.TableError with the remaining problems).
    Returns {status: ok | question | failed | error, explanation, question, changes, table, problems, reading (how the
    reader will read the tidied table: other names, separators, number formats), error, attempts}."""
    ctx = tidy_context(df, endpoint=endpoint, problems=problems, file_name=file_name)
    out: dict[str, Any] = {"status": "failed", "explanation": "", "question": "", "changes": [], "table": None,
                           "problems": [], "reading": [], "error": "", "attempts": 0}
    for attempt in (1, 2):
        out["attempts"] = attempt
        res = adapter.generate(TIDY_INSTRUCTIONS, ctx, TIDY_SCHEMA)
        if res.status != "ok":
            out.update(status="error", error=f"{res.error_code}: {res.error}")
            return out
        r = check_reply(res.data)
        out.update(explanation=r["explanation"], question=r["question"])
        if not r["can_tidy"]:
            out["status"] = "question"
            return out
        try:
            table, changes = apply_plan(df, r["steps"])
        except TidyError as e:
            out["error"] = str(e)
            ctx = {**ctx, "previous_attempt": {"steps": r["steps"], "error": str(e)}}
            continue
        out.update(table=table, changes=changes, error="")
        if check is not None:
            try:
                conv = check(reread(table))
                out["reading"] = list(getattr(conv, "warnings", None) or [])
            except ingest.TableError as e:
                out["problems"] = list(e.problems)
        out["status"] = "ok"
        return out
    return out


def reread(df: pd.DataFrame) -> pd.DataFrame:
    """The tidied table as the template reader sees an upload (header lower-cased, every cell text, row numbers)."""
    return ingest.read_table(io.StringIO(to_csv_text(df)))


__all__ = ["TIDY_INSTRUCTIONS", "TIDY_SCHEMA", "TidyError", "tidy_context", "check_reply", "apply_plan", "propose", "reread",
           "to_csv_text"]
