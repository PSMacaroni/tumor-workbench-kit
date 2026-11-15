"""FHIR R4: a Bundle or one resource, read for its clinical content only.

Each resource type reads the fields named below and nothing else, so a name, an identifier, a
contact detail, an address, a resource id or a full birth date never enters the file. A birth
date is cut to its year. ``Rejected.what`` is the resource type and its position, never its id.
"""

from __future__ import annotations

import base64
import json
import re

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
from tumorkit.intake.timeline_csv import treatment_entry
from tumorkit.model import Entry

NOT_READ = "resource type not read yet"
MEDICATIONS = ("MedicationStatement", "MedicationRequest", "MedicationAdministration")
_PARTIAL = re.compile(r"\d{4}(-\d{2})?")
_EXAMPLE_RESOURCES = [
    {"resourceType": "Patient", "gender": "female", "birthDate": "1970"},
    {"resourceType": "Condition", "code": {"text": "Synthetic diagnosis"},
     "stage": [{"summary": {"text": "Stage II"}}], "onsetDateTime": "2025-10-01"},
    {"resourceType": "Observation", "code": {"text": "CEA"}, "effectiveDateTime": "2025-10-03",
     "valueQuantity": {"value": 3.1, "unit": "ng/mL"}},
    {"resourceType": "MedicationStatement", "medicationCodeableConcept": {"text": "Chemotherapy"},
     "effectivePeriod": {"start": "2025-11-01", "end": "2026-03-31"}}]
EXAMPLE = json.dumps({"resourceType": "Bundle", "id": "synthetic-example-written-by-hand",
                      "type": "collection",
                      "entry": [{"resource": r} for r in _EXAMPLE_RESOURCES]}, indent=1).encode()


def _at(obj, *path):
    """``obj[path[0]][path[1]]...``, or None as soon as a step is missing or of the wrong type."""
    for step in path:
        if isinstance(step, int):
            obj = obj[step] if isinstance(obj, list) and len(obj) > step else None
        else:
            obj = obj.get(step) if isinstance(obj, dict) else None
    return obj


def _text(value) -> str:
    return value.strip() if isinstance(value, str) else ""


def _concept(concept) -> str:
    """A CodeableConcept's text, else its first coding's display."""
    return _text(_at(concept, "text")) or _text(_at(concept, "coding", 0, "display"))


def _number(value) -> float | None:
    return value if isinstance(value, (int, float)) and not isinstance(value, bool) else None


def _when(value, file, what: str, notes: list) -> str | None:
    text = _text(value)
    if _PARTIAL.fullmatch(text):
        notes.append(f"{what}: the date {text!r} gives only a year or a month, so the entry "
                     "has no date")
        return None
    return resolve_when(file, date=text)


def _read(kind: str, res: dict, file, what: str, out: Result) -> Entry | None:
    """The entry a resource gives (None for Patient). Raises ValueError with the reason."""
    source = f"FHIR {kind}"

    def when(*values):
        return _when(next((v for v in values if _text(v)), None), file, what, out.notes)

    if kind == "Patient":  # sex and birth year only
        year = _text(res.get("birthDate"))[:4]
        if _text(res.get("gender")):
            out.profile["sex"] = _text(res.get("gender"))
        if year.isdigit():
            out.profile["birth_year"] = int(year)
        return None
    if kind == "Condition":
        diagnosis, stage = _concept(res.get("code")), _concept(_at(res, "stage", 0, "summary"))
        if diagnosis:
            out.profile["diagnosis"] = diagnosis
        if stage:
            out.profile["stage"] = stage
        return Entry(kind="event", name=diagnosis or "Condition", result=stage, source=source,
                     date=when(res.get("onsetDateTime"), res.get("recordedDate")),
                     details={"note": ""})
    if kind == "Observation":
        value = _number(_at(res, "valueQuantity", "value"))
        if value is None:
            raise ValueError("no numeric value (valueQuantity)")
        unit = _text(_at(res, "valueQuantity", "unit")) or _text(_at(res, "valueQuantity", "code"))
        return lab_entry(_concept(res.get("code")), value, unit, source=source,
                         low=_number(_at(res, "referenceRange", 0, "low", "value")),
                         high=_number(_at(res, "referenceRange", 0, "high", "value")),
                         date=when(res.get("effectiveDateTime")))
    if kind == "DiagnosticReport":
        parts = [_text(res.get("conclusion"))]
        for form in res.get("presentedForm") or []:
            if _text(_at(form, "contentType")).startswith("text/plain"):
                try:
                    raw = base64.b64decode(_text(_at(form, "data")), validate=True)
                except ValueError:
                    raise ValueError("a plain-text presentedForm is not valid base64") from None
                parts.append(decode(raw).strip())
        text = "\n\n".join(p for p in parts if p)
        if not text:
            raise ValueError("no conclusion or plain-text presentedForm")
        return Entry(kind="document", name=_concept(res.get("code")) or "Diagnostic report",
                     result=text.splitlines()[0][:120], workbench="documents", source=source,
                     date=when(res.get("effectiveDateTime"), res.get("issued")),
                     details={"doc_type": "report", "text": text, "facts": [], "pages": None,
                              "attachment": None, "queued_reason": ""})
    if kind in MEDICATIONS:
        start = when(_at(res, "effectivePeriod", "start"), res.get("effectiveDateTime"),
                     res.get("authoredOn"))
        return treatment_entry(_concept(res.get("medicationCodeableConcept")), start,
                               when(_at(res, "effectivePeriod", "end")), source=source)
    if kind == "Procedure":
        name = _concept(res.get("code"))
        if not name:
            raise ValueError("no procedure code or text")
        return Entry(kind="procedure", name=name, source=source, details={"note": ""},
                     date=when(res.get("performedDateTime"),
                               _at(res, "performedPeriod", "start")))
    if kind == "ImagingStudy":
        modality = _text(_at(res, "series", 0, "modality", "code")) or None
        description = _text(res.get("description")) or None
        return Entry(kind="imaging", workbench="imaging", source=source, result=modality or "",
                     name=description or f"{modality or 'Imaging'} study",
                     date=when(res.get("started")),
                     details={"modality": modality, "body_part": None,
                              "description": description, "text": None, "read": None,
                              "header": None, "attachment": None})
    raise ValueError(NOT_READ)


def read(data, *, filename="", file=None) -> Result:
    """Profile fields and entries from a FHIR Bundle or a single resource."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    try:
        doc = json.loads(decode(data))
    except ValueError as err:  # json.JSONDecodeError
        return refused(filename, f"not JSON ({err})")
    if not _text(_at(doc, "resourceType")):
        return refused(filename, "not a FHIR resource (no resourceType)")
    if doc["resourceType"] == "Bundle":
        entries = doc.get("entry")
        items = [_at(e, "resource") for e in entries] if isinstance(entries, list) else []
        if not items:
            return refused(filename, "the bundle holds no resources")
    else:
        items = [doc]
    out = Result()
    for i, res in enumerate(items, start=1):
        kind = _text(_at(res, "resourceType"))
        what = f"{kind or 'entry'} {i}"
        if not kind:
            out.rejected.append(Rejected(what, "no resource"))
            continue
        try:
            entry = _read(kind, res, file, what, out)
        except ValueError as err:
            out.rejected.append(Rejected(what, str(err)))
            continue
        if entry is not None:
            out.entries.append(entry)
    return out


ADAPTER = register(Adapter(
    "fhir", "FHIR record", lambda name, head: b'"resourceType"' in head, read, EXAMPLE,
    "fhir_example.json",
    about="A FHIR R4 Bundle or resource. Sex and birth year only from Patient; never a name, "
          "an identifier or a contact detail."))
