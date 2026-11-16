"""Timeline CSV: treatment lines, procedures and events, one per row.

Columns: ``date`` or ``day`` or ``month``; ``kind`` (treatment, procedure, event); ``name``;
optional ``end date`` or ``end day`` or ``end month``, ``intent``, ``note``. Lines starting with
``#`` before the header are skipped. A spreadsheet export reads as well: a byte-order mark,
semicolons or tabs, CRLF and blank lines.
"""

from __future__ import annotations

import codecs
import csv
import io
import os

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
from tumorkit.model import Entry

KINDS = ("treatment", "procedure", "event")
COLUMNS = ("date", "day", "month", "kind", "name", "end date", "end day", "end month", "intent",
           "note")
EXAMPLE = (b"# Synthetic example, written by hand; not a real patient's record\n"
           b"date,kind,name,end date,intent,note\n"
           b"2025-11-20,procedure,Surgery,,,synthetic example written by hand\n"
           b"2025-12-15,treatment,Chemotherapy,2026-04-30,adjuvant,synthetic example\n"
           b"2026-06-01,event,Clinic review,,,synthetic example\n")


def treatment_entry(name, start: str | None, end: str | None = None, *, intent: str = "",
                    note: str = "", source: str = "") -> Entry:
    """One treatment line. Raises ValueError when it has no name or ends before it starts."""
    name = str(name or "").strip()
    if not name:
        raise ValueError("no name")
    if start and end and end < start:
        raise ValueError(f"it ends ({end}) before it starts ({start})")
    return Entry(kind="treatment", name=name, result=intent, date=start or None,
                 end_date=end or None, source=source, details={"intent": intent, "note": note})


def _number(text) -> str:
    return str(text or "").replace(",", ".")  # a decimal comma from a spreadsheet


def _entry(row: dict, file, source: str) -> Entry:
    kind = row.get("kind", "").lower()
    if kind not in KINDS:
        raise ValueError(f"kind {kind[:40]!r} is not one of {', '.join(KINDS)}")
    name, note = row.get("name", ""), row.get("note", "")
    if not name:
        raise ValueError("no name")
    when = resolve_when(file, date=row.get("date"), day=_number(row.get("day")),
                        month=_number(row.get("month")))
    if kind == "treatment":
        end = resolve_when(file, date=row.get("end date"), day=_number(row.get("end day")),
                           month=_number(row.get("end month")))
        return treatment_entry(name, when, end, intent=row.get("intent", ""), note=note,
                               source=source)
    return Entry(kind=kind, name=name, result=note, date=when, source=source,
                 details={"note": note})


def read(data, *, filename="", file=None) -> Result:
    """Entries from a timeline CSV; each refused row is ``Rejected("row 3", reason)``."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    lines = decode(data).split("\n")
    start = next((i for i, line in enumerate(lines) if not line.lstrip().startswith("#")),
                 len(lines))
    lines = lines[start:]  # comment lines before the header
    first = lines[0] if lines else ""
    try:
        rows = list(csv.reader(io.StringIO("\n".join(lines)),
                               delimiter=max(",;\t", key=first.count)))
    except csv.Error as err:
        return refused(filename, f"not a readable CSV ({err})")
    header = [h.strip().lower().replace("_", " ") for h in (rows[0] if rows else [])]
    if "kind" not in header or "name" not in header:
        return refused(filename, "no kind or name column")
    source = f"timeline_csv: {os.path.basename(filename)}" if filename else "timeline_csv"
    out = Result()
    unknown = [h for h in header if h and h not in COLUMNS]
    if unknown:
        out.notes.append(f"columns not read: {', '.join(unknown)} (the columns read are "
                         f"{', '.join(COLUMNS)})")
    for n, cells in enumerate(rows[1:], start=2):  # the header is row 1
        if not any(c.strip() for c in cells):
            continue
        row = {h: c.strip() for h, c in zip(header, cells, strict=False)}
        try:
            out.entries.append(_entry(row, file, source))
        except ValueError as err:
            out.rejected.append(Rejected(f"row {n}", str(err)))
    if not out.entries and not out.rejected:
        return refused(filename, "the file has a header and no rows")
    return out


def _accepts(name: str, head: bytes) -> bool:
    lines = head.removeprefix(codecs.BOM_UTF8).split(b"\n")
    header = next((line for line in lines if not line.lstrip().startswith(b"#")), b"")
    return name.lower().endswith((".csv", ".tsv", ".txt")) and b"kind" in header.lower()


ADAPTER = register(Adapter(
    "timeline_csv", "Timeline CSV", _accepts, read, EXAMPLE, "timeline_example.csv",
    about="Treatment lines, procedures and events: date, kind, name, end date, intent, note."))
