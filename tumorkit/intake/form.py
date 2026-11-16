"""Typed forms: values a person enters by hand, checked like a file's rows.

``FORMS`` is data, so an app draws each form from its fields. ``read`` checks required fields,
numbers, dates and choices, and gives the same entry shapes as the file routes, with
``source="typed"``. In a relative file a date field takes a day number.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from datetime import date

from tumorkit.intake import (
    Adapter,
    Rejected,
    Result,
    parse_json,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake.labs_reference import lab_entry
from tumorkit.intake.timeline_csv import treatment_entry
from tumorkit.model import Entry

TYPES = ("text", "number", "date", "choice", "long text")
# a comma before three digits: "1,234" is ambiguous, "0,125" is not (the integer part is zero)
_THOUSANDS = re.compile(r"[-+]?(\d+),\d{3}")  # one unbounded repeat, so a failed match is linear
_LONGEST = 40  # the longest number or date a form takes
_SHOWN = 40    # the most of a typed value a refusal quotes


@dataclass(frozen=True)
class Field:
    key: str
    label: str
    type: str          # one of TYPES
    required: bool = False
    choices: tuple = ()
    help: str = ""


FORMS: dict[str, list[Field]] = {
    "profile": [
        Field("sex", "Sex", "choice", choices=("female", "male", "other", "unknown")),
        Field("birth_year", "Birth year", "number", help="the year only"),
        Field("diagnosis", "Diagnosis", "text"),
        Field("stage", "Stage", "text"),
        Field("biomarkers", "Biomarkers", "long text", help="one per line, as name: value"),
    ],
    "lab value": [
        Field("analyte", "Analyte", "text", required=True),
        Field("value", "Value", "number", required=True),
        Field("unit", "Unit", "text"),
        Field("date", "Date", "date"),
        Field("low", "Reference low", "number", help="from the lab report, if it gives one"),
        Field("high", "Reference high", "number", help="from the lab report, if it gives one"),
    ],
    "treatment line": [
        Field("name", "Drug or regimen", "text", required=True),
        Field("date", "Start", "date"),
        Field("end_date", "Stop", "date", help="empty while it goes on"),
        Field("intent", "Intent", "text", help="for example adjuvant or palliative"),
        Field("note", "Note", "long text"),
    ],
    "event": [
        Field("name", "What happened", "text", required=True),
        Field("date", "Date", "date"),
        Field("note", "Note", "long text"),
    ],
    "note": [
        Field("title", "Title", "text"),
        Field("date", "Date", "date"),
        Field("text", "Note", "long text", required=True),
    ],
}
EXAMPLE = json.dumps({"name": "Synthetic example regimen", "date": "2026-01-10",
                      "intent": "adjuvant", "note": "synthetic example written by hand"}).encode()


def _value(field: Field, raw, file):
    """The checked value of one field, None when empty. Raises ValueError with the reason."""
    text = str(raw).strip() if raw is not None else ""
    if not text:
        if field.required:
            raise ValueError(f"{field.label} is required")
        return None
    shown = repr(text[:_SHOWN]) + ("..." if len(text) > _SHOWN else "")
    if field.type in ("number", "date") and len(text) > _LONGEST:
        raise ValueError(f"{shown} is too long for a {field.type} ({len(text)} characters; "
                         f"at most {_LONGEST})")
    if field.type == "number":
        m = _THOUSANDS.fullmatch(text)
        if m and m.group(1).strip("0"):
            raise ValueError(f"{shown} is ambiguous (a thousands separator or a decimal "
                             "comma): write it with a point, or with no separator")
        try:
            number = float(text.replace(",", "."))
        except ValueError:
            number = math.nan
        if not math.isfinite(number):
            raise ValueError(f"{shown} is not a number")
        return number
    if field.type == "date":
        relative = file is not None and file.dates == "relative"
        return resolve_when(file, day=text) if relative else resolve_when(file, date=text)
    if field.type == "choice" and text not in field.choices:
        raise ValueError(f"{shown} is not one of {', '.join(field.choices)}")
    return text


def _profile(v: dict, out: Result) -> None:
    """Fills ``out.profile`` when no field was refused."""
    year = v.get("birth_year")
    if year is not None and (not 1900 <= year <= date.today().year or year != int(year)):
        out.rejected.append(Rejected("Birth year", f"{year:g} is not a birth year"))
    lines = [line.strip() for line in (v.get("biomarkers") or "").splitlines() if line.strip()]
    bad = [n for n, line in enumerate(lines, start=1) if ":" not in line]
    if bad:
        out.rejected.append(Rejected("Biomarkers",
                                     f"line {bad[0]} is not written as name: value"))
    if out.rejected:
        return
    if year is not None:
        v["birth_year"] = int(year)
    v["biomarkers"] = dict(tuple(p.strip() for p in line.split(":", 1)) for line in lines) or None
    out.profile.update({k: x for k, x in v.items() if x is not None})


def _entry(name: str, v: dict) -> Entry:
    if name == "lab value":
        return lab_entry(v["analyte"], v["value"], v["unit"] or "", low=v["low"], high=v["high"],
                         date=v["date"], source="typed")
    if name == "treatment line":
        return treatment_entry(v["name"], v["date"], v["end_date"], intent=v["intent"] or "",
                               note=v["note"] or "", source="typed")
    if name == "event":
        return Entry(kind="event", name=v["name"], result=v["note"] or "", date=v["date"],
                     source="typed", details={"note": v["note"] or ""})
    text = v["text"]
    return Entry(kind="document", name=v["title"] or "Note", result=text.splitlines()[0][:120],
                 date=v["date"], workbench="documents", source="typed",
                 details={"doc_type": "note", "text": text, "facts": [], "pages": None,
                          "attachment": None, "queued_reason": ""})


def read(data: dict | bytes, *, form: str | None = None, file=None, filename="") -> Result:
    """The profile fields or the one entry a filled form gives; each bad field is refused with
    its label and the reason, and then nothing is accepted."""
    if not isinstance(form, str) or form not in FORMS:
        *rest, last = FORMS
        return refused("form", f"say which form: {', '.join(rest)} or {last}")
    if not isinstance(data, dict):
        try:
            data = parse_json(data)
        except ValueError as err:
            return refused(filename, str(err))
        if not isinstance(data, dict):
            return refused(filename, "not a filled form (expected a JSON object)")
    values, out = {}, Result()
    for field in FORMS[form]:
        try:
            values[field.key] = _value(field, data.get(field.key), file)
        except ValueError as err:
            out.rejected.append(Rejected(field.label, str(err)))
    if form == "profile":
        _profile(values, out)
    elif not out.rejected:
        try:
            out.entries.append(_entry(form, values))
        except ValueError as err:
            out.rejected.append(Rejected(form, str(err)))
    return out


ADAPTER = register(Adapter(
    "form", "Typed entry", lambda name, head: False, read, EXAMPLE, "treatment_line.json",
    about="Values typed into a form: " + ", ".join(FORMS) + ". Not a file route."))
