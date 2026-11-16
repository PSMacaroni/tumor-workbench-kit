"""Lab results as a CSV: one lab entry per accepted row, each refused row with its reason.

Columns: ``date``, ``day`` or ``month``; ``analyte`` (or ``marker``, ``test``); ``value``;
``unit``; optionally ``reference interval`` or ``reference limit`` ("3.5-5.0", "<30", ">60", or a
plain number read as the upper limit). Comma, semicolon or tab separated, as a spreadsheet saves
it; a decimal comma is read only when the separator is a semicolon or a tab. Lines starting with
``#`` before the header are skipped. Adapted from MuFFLe++ ``parse_labs``.
"""

from __future__ import annotations

import csv
import io
import os
import re
from dataclasses import replace

from tumorkit.intake import (
    Adapter,
    Rejected,
    Result,
    check_size,
    decode,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake.labs_reference import lab_entry

KEY = "labs_csv"
COLUMNS = {"month": "month", "day": "day", "date": "date", "marker": "analyte", "test": "analyte",
           "analyte": "analyte", "value": "value", "result": "value", "unit": "unit",
           "units": "unit", "reference limit": "limit", "reference": "limit", "limit": "limit",
           "upper limit": "limit", "reference interval": "limit", "reference range": "limit",
           "normal range": "limit", "range": "limit"}
_THOUSANDS = re.compile(r"[+-]?[1-9]\d{0,2}(?:[.,]\d{3})+(?:[.,]\d+)?")
EXAMPLE = b"""# Synthetic example, written by hand; not a real patient's results.
date,analyte,value,unit,reference interval
2026-01-05,CA 15-3,44,U/mL,<30
2026-01-05,CEA,3.6,ng/mL,<5
2026-01-05,Alkaline phosphatase,128,U/L,35-104
2026-01-05,Calcium,2.58,mmol/L,2.15-2.55
2026-01-05,Creatinine,72,umol/L,45-90
2026-01-05,Hemoglobin,11.2,g/dL,
2026-01-05,Platelets,168,x10^9/L,
2026-01-05,Glucose,7.4,mmol/L,3.9-5.5
2026-03-02,CA 15-3,58,U/mL,<30
2026-03-02,CEA,4.1,ng/mL,<5
2026-03-02,Alkaline phosphatase,188,U/L,35-104
2026-03-02,LDH,260,U/L,
"""


def reference_interval(text: str) -> tuple[float | None, float | None]:
    """A lab report's reference as (low, high): "3.5-5.0", "<30" or "≤30", ">60" or "≥60", or a
    plain number, read as the upper limit. Raises ValueError for anything else."""
    t = text.strip().replace("–", "-").replace("—", "-").replace(" ", "")
    if t[:1] in ("<", "≤"):
        return None, float(t.lstrip("<≤="))
    if t[:1] in (">", "≥"):
        return float(t.lstrip(">≥=")), None
    lo, sep, hi = t.partition("-")
    return (float(lo), float(hi)) if sep and lo else (None, float(t))


def _number(text: str, sep: str) -> str:
    """A cell's number as Python spells it. A decimal comma is read only with a ``;`` or tab
    separator. Raises ValueError when a separator could be a thousands one (6,500 or 250.000 or
    1.234,5; 0,125 is a decimal by its leading zero)."""
    t = text.strip()
    if _THOUSANDS.fullmatch(t) and (sep != "," or "," in t):
        raise ValueError(f"\"{t[:40]}\" could have a thousands separator or a decimal one: "
                         "write it without a thousands separator (such as 6500 or 6.5)")
    return t.replace(",", ".") if sep != "," and "." not in t else t


def _header(text: str) -> tuple[str, str]:
    """(the text from the header on, the separator the header uses)."""
    lines = text.splitlines(keepends=True)
    start = next((i for i, ln in enumerate(lines) if not ln.lstrip().startswith("#")), len(lines))
    head = lines[start] if start < len(lines) else ""
    sep = max((",", ";", "\t"), key=head.count)
    return "".join(lines[start:]), sep


number, header = _number, _header  # public: the other CSV routes read cells the same way


def read(data, *, filename="", file=None) -> Result:
    """The rows of a lab CSV as lab entries; refused rows say their row (the header is row 1)."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    text, sep = _header(decode(data))
    try:
        rows = list(csv.reader(io.StringIO(text), delimiter=sep))
    except csv.Error as err:
        return refused(filename, f"not a readable CSV ({err})")
    head = rows[0] if rows else []
    cols = [COLUMNS.get(" ".join(h.lower().replace("_", " ").split())) for h in head]
    need = [c for c in ("analyte", "value", "unit") if c not in cols]
    if not {"month", "day", "date"} & set(cols):
        need.insert(0, "month, day or date")
    if need:
        return refused(filename, f"missing column(s): {', '.join(need)}. Expected: date (or day "
                                 "or month), analyte, value, unit, and optionally a reference "
                                 "interval")
    source = f"{KEY}: {os.path.basename(filename)}" if filename else KEY
    out, units, seen_row = Result(), {}, False
    for n, raw in enumerate(rows[1:], start=2):
        r = {c: v.strip() for c, v in zip(cols, raw, strict=False) if c}  # short rows are fine
        if not any(r.values()):
            continue
        seen_row = True
        reason = _row(r, sep, file, units, source, out)
        if reason:
            out.rejected.append(Rejected(f"row {n}", reason))
    if not seen_row:
        return refused(filename, "the CSV has a header but no rows")
    return out


def _row(r: dict, sep: str, file, units: dict, source: str, out: Result) -> str | None:
    """Adds the row's entry to ``out``, or returns why the row is refused."""
    name = " ".join(r.get("analyte", "").split())
    if not name:
        return "no analyte name"
    raw, unit = r.get("value", ""), r.get("unit", "")
    try:
        value = _number(raw, sep)
    except ValueError as err:
        return f"value {err}"
    try:
        if not float(value) > 0:
            return f"value {value[:40]} is not above 0"
    except ValueError:
        return f"value \"{raw[:40]}\" is not a number"
    low = high = None
    if r.get("limit"):
        try:
            limit = re.sub(r"\d[\d.,]*", lambda m: _number(m.group(), sep), r["limit"])
        except ValueError as err:
            return f"reference {err}"
        try:
            low, high = reference_interval(limit)
        except ValueError:
            return (f"reference \"{r['limit'][:40]}\" is not a number or an interval (3.5-5.0, "
                    "<30, >60)")
    try:
        when = resolve_when(file, date=r.get("date"), day=r.get("day"), month=r.get("month"))
        e = lab_entry(name, value, unit, low=low, high=high, date=when, source=source)
    except ValueError as err:
        return str(err)
    e = replace(e, details={**e.details, "reported": f"{raw} {unit}".strip()})  # as the file says
    if not e.details["known"]:  # not in the reference table: kept as reported, one unit per file
        if not unit:
            return f"{name} is not in the reference table, so it needs a unit"
        if units.setdefault(name.lower(), unit) != unit:
            return (f"unit \"{unit[:40]}\" differs from this file's earlier "
                    f"{units[name.lower()][:40]} for {name}; not converted")
    out.entries.append(e)
    return None


def _accepts(filename: str, head: bytes) -> bool:
    first = _header(decode(head))[0].split("\n", 1)[0].lower()
    return filename.lower().endswith((".csv", ".tsv", ".txt")) and "value" in first and any(
        w in first for w in ("analyte", "marker", "test"))


ADAPTER = register(Adapter(
    KEY, "Lab results (CSV)", _accepts, read, example=EXAMPLE, example_name="labs.csv",
    about="date, analyte, value, unit and an optional reference interval per row; known "
          "analytes converted to the reference table's unit, others kept as reported"))
