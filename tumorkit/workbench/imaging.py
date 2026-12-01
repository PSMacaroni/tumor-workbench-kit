"""Imaging: studies from DICOM headers, FHIR and reports, and what each report states over time
(progression, response or stable)."""

from __future__ import annotations

from tumorkit.model import (
    IMPLEMENTED,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    by_date,
    count,
    show_date,
)
from tumorkit.workbench import Workbench, register

PROGRESSION = "the newest report with a stated read states progression"
READ = {"progression": "progression", "response": "response", "stable": "stable disease"}


def studies(file: PatientFile) -> list[dict]:
    """Every imaging study in date order, with the read its report states, if any, and how many
    lesion measurements it carries (the response workbench reads those)."""
    out = []
    for e in by_date(x for x in file.active if x.kind == "imaging"):
        d, read = e.details, e.details.get("read") or {}
        lesions = d.get("lesions")
        out.append({"entry_id": e.id, "date": e.date, "modality": d.get("modality"),
                    "body_part": d.get("body_part"), "description": d.get("description"),
                    "status": read.get("status"), "new_sites": list(read.get("new_sites") or []),
                    "lesions": len(lesions) if isinstance(lesions, (list, tuple)) else 0})
    return out


def _what(file: PatientFile, s: dict) -> str:
    """One sentence for a stated read: "CT chest of 2026-02-20: the report states progression;
    new sites named: bone"."""
    study = file.entry(s["entry_id"]).name.strip()  # an entry always has a name
    names = (x if x.isupper() else x.lower() for x in s["new_sites"])  # "CNS" stays "CNS"
    sites = f"; new sites named: {', '.join(names)}" if s["new_sites"] else ""
    read = READ.get(s["status"], s["status"])
    return f"{study} of {show_date(file, s['date'])}: the report states {read}{sites}"


def findings(file: PatientFile) -> list[Finding]:
    return [Finding(f"img:{s['entry_id']}:read", _what(file, s) + ".", OBSERVED, "imaging",
                    (s["entry_id"],), {"value": s["status"]})
            for s in studies(file) if s["status"]]


def _newest_read(file: PatientFile) -> dict | None:
    """The newest study whose report states a read (dated ones before undated)."""
    stated = [s for s in studies(file) if s["status"]]
    return next((x for x in reversed(stated) if x["date"]), stated[-1]) if stated else None


def alerts(file: PatientFile) -> list[Alert]:
    """An alert when the newest report that states a read states progression; a later response
    or stable disease clears it."""
    s = _newest_read(file)
    if s is None or s["status"] != "progression":
        return []
    return [Alert(_what(file, s) + ".", OBSERVED, PROGRESSION, None, s["date"], "moderate",
                  "Read from the report's sentences by text rules, with negated and hedged "
                  "sentences set aside; the report itself is the record.",
                  3, ("imaging", s["entry_id"]), "img:progression")]


def summary(file: PatientFile) -> dict:
    rows = studies(file)
    if not rows:
        return {"headline": "No imaging", "lines": [], "count": 0}
    s = _newest_read(file)
    latest = f"latest stated read: {READ.get(s['status'], s['status'])}" if s else "no stated read"
    return {"headline": f"{count(len(rows), 'study', 'studies')}, {latest}",
            "lines": [f.text for f in findings(file)], "count": len(rows)}


def methods() -> list[dict]:
    return [{"rule": "what each report states (progression, response or stable), negated and "
                     "hedged sentences set aside", "source": None, "status": IMPLEMENTED,
             "applies_to": "every cancer"},
            {"rule": f"an alert when {PROGRESSION}; a later response or stable disease clears it",
             "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"}]


WORKBENCH = register(Workbench(
    key="imaging", title="Imaging", kinds=("imaging",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.imaging:render"))
