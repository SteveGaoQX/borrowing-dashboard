"""Upload template: one CSV in a fixed layout, checked row by row, turned into the platform dataset JSON.

Two layouts, told apart by their columns:

- one row per arm (summary counts; binary and continuous endpoints): ``study``, ``source``, ``arm``, ``n``, then ``events``
  (binary) or ``mean`` and ``sd`` (continuous);
- one row per patient (every endpoint): ``id``, ``study``, ``source``, ``arm``, then ``outcome`` (binary 0/1, continuous a
  number) or ``time`` and ``event`` (survival, 1 = event, 0 = censored). Every other column is a covariate: numeric, with
  categories coded as 0/1 indicators.

``source`` is ``current`` or ``historical``; ``arm`` is ``treatment`` or ``control``. Column names are fixed (case and
surrounding spaces are ignored); their order is free. The endpoint type, the outcome's name and direction, whether the trial
is randomized and, for survival, the time unit and the interval cut points come from the upload form, not from the table.
Every problem is reported with its spreadsheet row (the header is row 1) and column. The converted dataset then goes
through ``check_dataset`` like every other dataset; nothing here is a statistical computation beyond counts, means, standard
deviations and the per-interval events and exposure of the survival model.
"""
from __future__ import annotations

import datetime as dt
import difflib
import io
import json
import math
import re
from dataclasses import dataclass, field
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXAMPLES_DIR
from .schemas import SchemaError, check_dataset

ENDPOINTS = ("binary", "continuous", "survival")
DIRECTIONS = ("higher_is_better", "lower_is_better")
SOURCES = ("current", "historical")
ARMS = ("treatment", "control")
BASE = ("study", "source", "arm")
ARM_LAYOUT = {"binary": ("n", "events"), "continuous": ("n", "mean", "sd")}
PATIENT_LAYOUT = {"binary": ("id", "outcome"), "continuous": ("id", "outcome"), "survival": ("id", "time", "event")}
KNOWN = set(BASE) | {"id", "n", "events", "mean", "sd", "outcome", "time", "event"}
PER_COLUMN = 5          # problems listed per column before "and k more"
INTERVALS = 6           # automatic survival cut points: this many intervals

# The templates are the bundled examples written in the template layout, so a downloaded template uploads as it is.
TEMPLATE_SOURCES = {
    ("binary", "arm"): "synthetic_concordant_v1",
    ("continuous", "arm"): "rbest_crohn",
    ("binary", "patient"): "synthetic_pscl_balanced_v1",
    ("continuous", "patient"): "synthetic_pscl_continuous_imbalanced_v1",
    ("survival", "patient"): "synthetic_survival_v1",
}


class TableError(ValueError):
    """The table cannot be used; ``problems`` lists every reason found, each with its row and column where there is one."""

    def __init__(self, problems: list[str]):
        super().__init__("; ".join(problems))
        self.problems = list(problems)


@dataclass
class Converted:
    dataset: dict
    participants: pd.DataFrame | None          # saved next to the dataset JSON under dataset["participant_level"]["path"]
    warnings: list[str] = field(default_factory=list)


# ---- reading -------------------------------------------------------------------------------------------------------
def _text_of(source) -> str:
    try:
        if hasattr(source, "read"):
            data = source.read()
        else:
            data = Path(source).read_bytes()
        if isinstance(data, bytes):
            data = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise TableError(["The file is not UTF-8 text. Save the sheet as CSV (UTF-8) and upload that file."]) from None
    return data.removeprefix("\ufeff")


def read_table(source) -> pd.DataFrame:
    """Read the uploaded CSV as text (ids and study labels such as "01" stay as written); headers lower-cased and stripped.

    pandas reads every line as data (header=None, blank lines kept) and the first line is taken as the header here, so
    the header is the record pandas sees (any line ending) and nothing is inferred from it: pandas would rename a repeated
    name ("age", "age.1"), turning the repeat into an extra covariate, and would take the first column as an index when
    the data rows have one more value than the header has names, shifting every column by one. Blank lines above the
    header are cut first (pandas sizes the table by its first line); blank lines below it are dropped, and every data row
    keeps its spreadsheet row number (`df.attrs["rows"]`, its line in the file), so a problem is reported at the row the
    analyst sees."""
    text = _text_of(source)
    lines = text.splitlines(keepends=True)
    lead = 0
    while lead < len(lines) and not lines[lead].strip():
        lead += 1
    try:
        raw = pd.read_csv(io.StringIO("".join(lines[lead:])), header=None, dtype=str, keep_default_na=False,
                          skipinitialspace=True, skip_blank_lines=False)
    except pd.errors.ParserError as exc:
        m = re.search(r"Expected (\d+) fields in line (\d+), saw (\d+)", str(exc))
        if m:
            raise TableError([(f"Line {int(m[2]) + lead} of the file has {m[3]} values but the header row names only {m[1]} "
                               "columns: name the extra column or delete its values.")]) from None
        raise TableError([(f"The file could not be read as a CSV table (ParserError: {exc}). "
                           "Save the sheet as CSV (UTF-8) and upload that file.")]) from None
    except pd.errors.EmptyDataError:
        raise TableError(["The file is empty."]) from None
    raw = raw.fillna("").apply(lambda col: col.str.strip())      # a short row is padded; its gaps are empty values
    header = [str(c).lower() for c in raw.iloc[0]]
    dupes = sorted({c for c in header if c and header.count(c) > 1})
    if dupes:
        raise TableError([f"Column names appear more than once in the header row: {', '.join(dupes)}; every column needs its own name."])
    data = raw.iloc[1:]
    df = data[~(data == "").all(axis=1)]                         # blank lines dropped, line index kept
    df.columns = header
    unnamed = [i for i, c in enumerate(header) if not c]
    if any((df.iloc[:, i] != "").any() for i in unnamed):
        raise TableError([f"A column with values has no name in the header row (row {lead + 1}); name it or delete it."])
    df = df.iloc[:, [i for i, c in enumerate(header) if c]]              # empty unnamed columns: a sheet's trailing commas
    if df.empty:
        raise TableError(["The table has a header but no data rows."])
    rows = [lead + int(i) + 1 for i in df.index]
    df = df.reset_index(drop=True)
    df.attrs["rows"] = rows
    return df


def layout_of(df: pd.DataFrame) -> str:
    if "id" in df.columns:
        return "patient"
    if "n" in df.columns:
        return "arm"
    raise TableError([("The table needs either an id column (one row per patient) or an n column (one row per arm, "
                       "summary counts). Download the template to see both layouts.")])


def parse_breaks(text: str | None) -> list[float] | None:
    """'0, 3, 6, 12' -> [0, 3, 6, 12]; empty -> None (cut points chosen from the data)."""
    if text is None or not str(text).strip():
        return None
    try:
        return [float(x) for x in re.split(r"[,\s;]+", str(text).strip()) if x]
    except ValueError:
        raise TableError([f"Interval cut points must be numbers separated by commas, for example 0, 3, 6, 12 (got {text!r})."]) from None


def slug(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("._-")
    return s or "uploaded_table"


# ---- row-level checks -------------------------------------------------------------------------------------------------
class _Problems:
    def __init__(self, rows: list[int] | None = None):
        self.items: list[str] = []
        self.per_column: dict[str, int] = {}
        self.rows = rows             # spreadsheet row of each data row (read_table); None: the header is row 1, no gaps

    def add(self, text: str):
        self.items.append(text)

    def cell(self, i: int, column: str, text: str):
        """Data row i (0-based) at its spreadsheet row."""
        k = self.per_column.get(column, 0)
        self.per_column[column] = k + 1
        if k < PER_COLUMN:
            row = self.rows[i] if self.rows is not None and len(self.rows) > i else i + 2
            self.items.append(f"row {row}, column {column}: {text}")

    def finish_columns(self):
        for column, k in self.per_column.items():
            if k > PER_COLUMN:
                self.items.append(f"column {column}: {k - PER_COLUMN} more row(s) with the same kind of problem")
        self.per_column = {}

    def raise_if_any(self):
        self.finish_columns()
        if self.items:
            # cell problems in spreadsheet order, then the ones about the table as a whole
            row = lambda s: int(re.match(r"row (\d+),", s).group(1)) if re.match(r"row \d+,", s) else None
            cells = sorted((s for s in self.items if row(s) is not None), key=row)
            raise TableError(cells + [s for s in self.items if row(s) is None])


def _require(df: pd.DataFrame, needed: tuple[str, ...], layout: str, endpoint: str) -> None:
    missing = [c for c in needed if c not in df.columns]
    if not missing:
        return
    problems = [f"Missing column(s) for a {endpoint} endpoint, one row per {layout}: {', '.join(missing)}."]
    for c in missing:
        close = difflib.get_close_matches(c, [x for x in df.columns if x not in needed], n=1, cutoff=0.6)
        if close:
            problems.append(f"Column {close[0]!r} looks like {c!r}; rename it to {c!r}.")
    raise TableError(problems)


def _labels(df: pd.DataFrame, p: _Problems) -> None:
    for column, allowed in (("source", SOURCES), ("arm", ARMS)):
        df[column] = df[column].str.lower()
        for i, v in df[column].items():
            if v not in allowed:
                p.cell(i, column, f"{v!r} is not one of {', '.join(allowed)}")
    for i, v in df["study"].items():
        if not v:
            p.cell(i, "study", "empty; every row needs a study label")


def _numbers(df: pd.DataFrame, column: str, p: _Problems, *, integer=False, minimum=None, strict=False,
             allowed: tuple | None = None, what: str = "a number") -> pd.Series:
    out = pd.to_numeric(df[column], errors="coerce")
    for i, raw in df[column].items():
        x = out[i]
        if raw == "" or pd.isna(x) or not math.isfinite(float(x)):
            p.cell(i, column, f"{raw!r} is not {what}" if raw != "" else "empty")
        elif allowed is not None and x not in allowed:
            p.cell(i, column, f"{raw!r} must be {' or '.join(str(a) for a in allowed)}")
        elif integer and float(x) != int(x):
            p.cell(i, column, f"{raw!r} must be a whole number")
        elif minimum is not None and (x <= minimum if strict else x < minimum):
            p.cell(i, column, f"{raw!r} must be {'greater than' if strict else 'at least'} {minimum:g}")
    return out.where(np.isfinite(out))       # infinities count as missing in later comparisons; they are reported above


def _structure(df: pd.DataFrame, p: _Problems, *, one_row_per_arm: bool) -> tuple[str | None, list[str]]:
    """One current trial with both arms; historical rows are control arms of other studies; at least one of them."""
    current = df[df["source"] == "current"]
    historical = df[df["source"] == "historical"]
    labels = sorted(set(current["study"]))
    label = labels[0] if len(labels) == 1 else None
    if not len(current):
        p.add("No row has source current: the table needs the current trial's treatment and control arms.")
    elif len(labels) > 1:
        p.add(f"Rows with source current belong to more than one study ({', '.join(labels)}); the current trial is one study.")
    arms = list(current["arm"])
    for arm in ARMS:
        if len(current) and arm not in arms:
            p.add(f"The current trial has no {arm} {'row' if one_row_per_arm else 'patients'}.")
        if one_row_per_arm and arms.count(arm) > 1:
            p.add(f"The current trial has {arms.count(arm)} {arm} rows; one row per arm.")
    for i, r in historical.iterrows():
        if r["arm"] == "treatment":
            p.cell(i, "arm", "historical rows must be control arms (only the control arm borrows)")
    hist_ids = list(dict.fromkeys(historical["study"]))
    if not hist_ids:
        p.add("No row has source historical: borrowing needs at least one historical control study.")
    if label is not None and label in hist_ids:
        p.add(f"Study {label!r} appears as both current and historical; give the historical studies their own labels.")
    if one_row_per_arm:
        dup = sorted({s for s in historical["study"] if list(historical["study"]).count(s) > 1})
        if dup:
            p.add(f"Historical studies with more than one row: {', '.join(dup)}; one row per historical control arm.")
    return label, hist_ids


# ---- conversion ---------------------------------------------------------------------------------------------------------
def dataset_from_table(df: pd.DataFrame, *, endpoint: str, name: str, direction: str = "higher_is_better",
                       dataset_id: str = "uploaded_table", title: str | None = None, randomized: bool = True,
                       time_unit: str | None = None, time_breaks: list[float] | None = None,
                       definitions_match: bool = True, filename: str | None = None) -> Converted:
    """Check the table and build the platform dataset. Raises TableError with every problem found."""
    settings = []
    if endpoint not in ENDPOINTS:
        settings.append(f"Endpoint type must be one of {', '.join(ENDPOINTS)}.")
    if direction not in DIRECTIONS:
        settings.append(f"Direction must be one of {', '.join(DIRECTIONS)}.")
    if not str(name or "").strip():
        settings.append("Enter the outcome's name (for example: response, overall survival).")
    if endpoint == "survival" and not str(time_unit or "").strip():
        settings.append("Enter the time unit of the survival times (for example: months).")
    if settings:
        raise TableError(settings)
    rows = df.attrs.get("rows")
    if rows is not None and len(rows) != len(df):
        rows = None
    df = df.copy().reset_index(drop=True)
    layout = layout_of(df)
    if endpoint == "survival" and layout == "arm":
        raise TableError(["Survival data need one row per patient: columns id, study, source, arm, time, event."])
    needed = BASE + (ARM_LAYOUT[endpoint] if layout == "arm" else PATIENT_LAYOUT[endpoint])
    _require(df, needed, layout, endpoint)
    if layout == "arm":
        unknown = [c for c in df.columns if c not in needed]
        if unknown:
            hints = [f"{c!r} (did you mean {difflib.get_close_matches(c, sorted(KNOWN), n=1, cutoff=0.6)[0]!r}?)"
                     if difflib.get_close_matches(c, sorted(KNOWN), n=1, cutoff=0.6) else repr(c) for c in unknown]
            raise TableError([(f"Columns a {endpoint} table with one row per arm does not use: {', '.join(hints)}. "
                               f"The columns are {', '.join(needed)}.")])
    ds = {"schema_version": "0.1", "dataset_id": slug(dataset_id),
          "title": title or f"Uploaded table{f' ({filename})' if filename else ''}",
          "endpoint": {"type": endpoint, "name": str(name).strip(), "direction": direction},
          "design": {"arms": 2, "randomized": bool(randomized)},
          "participant_level": None,
          "provenance": {"source": "user_upload", "created_at": dt.date.today().isoformat(),
                         "notes": f"converted from the upload template{f' file {filename}' if filename else ''}"}}
    p = _Problems(rows)
    _labels(df, p)
    if layout == "arm":
        return _from_arms(df, ds, p, endpoint, definitions_match)
    return _from_patients(df, ds, p, endpoint, definitions_match, time_unit, time_breaks)


def _from_arms(df, ds, p: _Problems, endpoint: str, definitions_match: bool) -> Converted:
    n = _numbers(df, "n", p, integer=True, minimum=1, what="a whole number of patients")
    if endpoint == "binary":
        x = _numbers(df, "events", p, integer=True, minimum=0, what="a whole number of events")
        for i in df.index:
            if not pd.isna(n[i]) and not pd.isna(x[i]) and x[i] > n[i]:
                p.cell(i, "events", f"{int(x[i])} events but only {int(n[i])} patients")
    else:
        mean = _numbers(df, "mean", p)
        sd = _numbers(df, "sd", p, minimum=0, strict=True)
    p.finish_columns()
    _, hist_ids = _structure(df, p, one_row_per_arm=True)
    p.raise_if_any()

    def arm(i) -> dict:
        return {"n": int(n[i]), "x": int(x[i])} if endpoint == "binary" else \
            {"n": int(n[i]), "mean": float(mean[i]), "sd": float(sd[i])}

    cur = df[df["source"] == "current"]
    ds["current"] = {a: arm(cur.index[cur["arm"] == a][0]) for a in ARMS}
    ds["historical"] = [{"study_id": s, "arm": "control", **arm(df.index[(df["source"] == "historical") & (df["study"] == s)][0]),
                         "endpoint_definition_matches": bool(definitions_match), "source": "uploaded table"} for s in hist_ids]
    return Converted(_order(ds), None, [])


_WHOLE_NUMBER = re.compile(r"0|[1-9][0-9]*")


def _read_back_problems(df: pd.DataFrame, p: _Problems) -> None:
    """The records file of a binary or continuous table (written when it has covariates) is read back by readers that
    guess column types: the dataset check (schemas.participant_level_issues) and the R engines. A column of numbers comes
    back as numbers, so a study label such as 02 or 1.0 would no longer match its study in the dataset, and ids that are
    the same number (1 and 01) would count as duplicates. Survival records are read as text and are not affected."""
    if pd.to_numeric(df["study"], errors="coerce").notna().all():
        for i in df.index[~df["study"].str.fullmatch(_WHOLE_NUMBER)]:
            p.cell(i, "study", (f"{df.at[i, 'study']!r} would be read back as a number and no longer match its study; when "
                                "every label is a number, use whole numbers without leading zeros, or labels with letters "
                                "(for example S02)"))
    num = pd.to_numeric(df["id"], errors="coerce")
    if num.notna().all():
        for i in df.index[num.duplicated(keep=False) & ~df["id"].duplicated(keep=False)]:
            p.cell(i, "id", (f"{df.at[i, 'id']!r} is the same number as another id, and the records are read back as "
                             "numbers; use ids that differ as numbers or contain letters (for example P001)"))


def _from_patients(df, ds, p: _Problems, endpoint: str, definitions_match: bool, time_unit, time_breaks) -> Converted:
    warnings: list[str] = []
    for i, v in df["id"].items():
        if not v:
            p.cell(i, "id", "empty; every patient needs an id")
    dup = df["id"][df["id"].duplicated(keep=False) & (df["id"] != "")]
    for i in dup.index:
        p.cell(i, "id", f"{df.at[i, 'id']!r} appears more than once")
    outcome_cols = ("outcome",) if endpoint != "survival" else ("time", "event")
    covariates = [c for c in df.columns if c not in BASE + ("id",) + outcome_cols]
    if endpoint == "binary":
        _numbers(df, "outcome", p, allowed=(0, 1), what="0 or 1")
        bad = [v for v in pd.to_numeric(df["outcome"], errors="coerce").dropna().unique() if v not in (0, 1)]
        if bad:
            p.add("The outcome has values other than 0 and 1; if it is a measurement, choose the continuous endpoint.")
    elif endpoint == "continuous":
        _numbers(df, "outcome", p)
        if set(pd.to_numeric(df["outcome"], errors="coerce").dropna().unique()) <= {0, 1}:
            warnings.append("The outcome only takes the values 0 and 1: check that the endpoint is not binary.")
    else:
        _numbers(df, "time", p, minimum=0, strict=True, what="a positive time")
        _numbers(df, "event", p, allowed=(0, 1), what="1 (event) or 0 (censored)")
    for c in covariates:
        _numbers(df, c, p, what="a number (code categories as 0/1 columns)")
    if covariates and endpoint != "survival":
        _read_back_problems(df, p)
    p.finish_columns()
    label, hist_ids = _structure(df, p, one_row_per_arm=False)
    if endpoint == "continuous" and label is not None:
        for (s, a), mask in _groups(df, label, hist_ids).items():
            if int(mask.sum()) < 2:
                p.add(f"{s} {a}: a continuous endpoint needs at least two patients to give a standard deviation.")
    p.raise_if_any()

    participants = df.copy()
    keep = ["id", "study", "source", "arm", *outcome_cols, *covariates]
    participants = participants[keep]
    for c in outcome_cols + tuple(covariates):
        participants[c] = pd.to_numeric(participants[c])
    if endpoint == "survival":
        participants["event"] = participants["event"].astype(int)
    elif endpoint == "binary":
        participants["outcome"] = participants["outcome"].astype(int)
    columns = {"id": "id", "source": "source", "arm": "arm", "study": "study"}

    if endpoint == "survival":
        from .survival import arm_summary, interval_summary
        breaks = time_breaks
        if breaks is None:
            breaks = _default_breaks(participants)
            warnings.append(f"Interval cut points chosen from the data: {', '.join(f'{b:g}' for b in breaks)} "
                            f"({time_unit}). Enter your own in the form to change them.")
        if len(breaks) < 2 or breaks[0] != 0 or any(not b2 > b1 for b1, b2 in pairwise(breaks)):
            raise TableError(["Interval cut points must start at 0 and increase, for example 0, 3, 6, 12."])
        ds["endpoint"].update(time_unit=str(time_unit).strip(), time_breaks=[float(b) for b in breaks])
        cur = participants[participants["source"] == "current"]
        ds["current"] = {a: arm_summary(cur.loc[cur["arm"] == a, "time"], cur.loc[cur["arm"] == a, "event"], breaks) for a in ARMS}
        ds["historical"] = []
        for s in hist_ids:
            h = participants[(participants["source"] == "historical") & (participants["study"] == s)]
            r, E = interval_summary(h["time"], h["event"], breaks)
            ds["historical"].append({"study_id": s, "arm": "control", "format": "participant_level", "n": len(h),
                                     "interval_events": r, "interval_exposure": [round(x, 10) for x in E],
                                     "endpoint_definition_matches": bool(definitions_match), "source": "uploaded table"})
        columns.update(time="time", event="event")
        if covariates:
            columns["covariates"] = covariates
        ds["participant_level"] = {"path": f"{ds['dataset_id']}.participants.csv", "format": "csv", "columns": columns}
        return Converted(_order(ds), participants, warnings)

    def summary(mask) -> dict:
        v = participants.loc[mask, "outcome"].astype(float)
        if endpoint == "binary":
            return {"n": int(mask.sum()), "x": int(v.sum())}
        return {"n": int(mask.sum()), "mean": float(v.mean()), "sd": float(v.std(ddof=1))}

    groups = _groups(participants, label, hist_ids)
    ds["current"] = {a: summary(groups[("current trial", a)]) for a in ARMS}
    ds["historical"] = [{"study_id": s, "arm": "control", **summary(groups[(f"historical study {s}", "control")]),
                         "endpoint_definition_matches": bool(definitions_match), "source": "uploaded table"} for s in hist_ids]
    if covariates:
        columns.update(outcome="outcome", covariates=covariates)
        ds["participant_level"] = {"path": f"{ds['dataset_id']}.participants.csv", "format": "csv", "columns": columns}
        return Converted(_order(ds), participants, warnings)
    warnings.append("No covariate columns: the records are kept as summary counts only; the covariate-aware methods "
                    "(PSCL, PS-SAM) need at least one covariate.")
    return Converted(_order(ds), None, warnings)


def _groups(df: pd.DataFrame, label: str, hist_ids: list[str]) -> dict:
    src, arm = df["source"], df["arm"]
    out = {("current trial", a): (src == "current") & (arm == a) for a in ARMS}
    for s in hist_ids:
        out[(f"historical study {s}", "control")] = (src == "historical") & (df["study"] == s)
    return out


def _default_breaks(participants: pd.DataFrame) -> list[float]:
    """0, the event-time quantiles that split the events into INTERVALS groups, and the longest follow-up (rounded up)."""
    t = participants["time"].astype(float)
    ev = t[participants["event"] == 1]
    last = float(_nice_up(t.max()))
    inner = [] if ev.empty else sorted({float(_nice(q)) for q in np.quantile(ev, [k / INTERVALS for k in range(1, INTERVALS)])})
    return [0.0] + [b for b in inner if 0 < b < last] + [last]


def _nice(x: float) -> float:
    if x <= 0:
        return 0.0
    digits = 2 - math.floor(math.log10(x)) - 1
    return round(x, digits)


def _nice_up(x: float) -> float:
    if x <= 0:
        return 1.0
    step = 10 ** (math.floor(math.log10(x)) - 1)
    return math.ceil(x / step) * step


def _order(ds: dict) -> dict:
    keys = ("schema_version", "dataset_id", "title", "endpoint", "design", "current", "historical", "participant_level", "provenance")
    return {k: ds[k] for k in keys if k in ds}


# ---- saving and templates ------------------------------------------------------------------------------------------------
def write_dataset(converted: Converted, directory: Path) -> tuple[Path, list[str]]:
    """Write the dataset JSON (and the participant CSV) and run the platform's full dataset check on them."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    ds = converted.dataset
    if converted.participants is not None:
        converted.participants.to_csv(directory / ds["participant_level"]["path"], index=False)
    path = directory / f"{ds['dataset_id']}.json"
    path.write_text(json.dumps(ds, indent=1, ensure_ascii=False), encoding="utf-8")
    try:
        warnings = check_dataset(ds, directory)
    except SchemaError as exc:
        raise TableError([f"The converted dataset failed the platform's dataset check: {exc}"]) from None
    return path, converted.warnings + list(warnings)


def template_table(endpoint: str, layout: str) -> pd.DataFrame:
    """The bundled example for this endpoint in the template layout (one row per arm or per patient)."""
    if endpoint == "survival" and layout == "arm":
        raise TableError(["Survival data need one row per patient; download the patient template."])
    key = (endpoint, layout)
    if key not in TEMPLATE_SOURCES:
        raise TableError([f"No template for endpoint {endpoint!r} with one row per {layout!r}."])
    ds_path = EXAMPLES_DIR / "datasets" / f"{TEMPLATE_SOURCES[key]}.json"
    ds = json.loads(ds_path.read_text())
    if layout == "arm":
        label = "TRIAL"
        fields = ("events",) if endpoint == "binary" else ("mean", "sd")
        pick = (lambda a: {"events": a["x"]}) if endpoint == "binary" else (lambda a: {"mean": a["mean"], "sd": a["sd"]})
        rows = [{"study": label, "source": "current", "arm": a, "n": ds["current"][a]["n"], **pick(ds["current"][a])} for a in ARMS]
        rows += [{"study": h["study_id"], "source": "historical", "arm": "control", "n": h["n"], **pick(h)} for h in ds["historical"]]
        return pd.DataFrame(rows, columns=["study", "source", "arm", "n", *fields])
    pl = ds["participant_level"]
    cols = pl["columns"]
    raw = pd.read_csv(ds_path.parent / pl["path"], dtype=str, keep_default_na=False)
    outcome = ["time", "event"] if endpoint == "survival" else ["outcome"]
    out = pd.DataFrame({"id": raw[cols["id"]], "study": raw[cols["study"]] if cols.get("study") else raw[cols["source"]],
                        "source": raw[cols["source"]], "arm": raw[cols["arm"]]})
    for c in outcome:
        out[c] = raw[cols[c]]
    for c in cols.get("covariates", []):
        out[c] = raw[c]
    return out
