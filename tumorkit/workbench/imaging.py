"""Imaging: studies from DICOM headers, FHIR and reports, and what each report states over time
(progression, response or stable)."""

from __future__ import annotations

from tumorkit.model import IMPLEMENTED, OBSERVED, Alert, Finding, PatientFile, show_date
from tumorkit.timeline import by_date, count
from tumorkit.workbench import Workbench, register

PROGRESSION = "the newest report that states progression"


def studies(file: PatientFile) -> list[dict]:
    """Every imaging study in date order, with the read its report states, if any."""
    out = []
    for e in by_date(x for x in file.active if x.kind == "imaging"):
        d, read = e.details, e.details.get("read") or {}
        out.append({"entry_id": e.id, "date": e.date, "modality": d.get("modality"),
                    "body_part": d.get("body_part"), "description": d.get("description"),
                    "status": read.get("status"), "new_sites": list(read.get("new_sites") or [])})
    return out


def _what(file: PatientFile, s: dict) -> str:
    study = " ".join(x for x in (s["modality"], s["body_part"]) if x) or "imaging"
    sites = f"; new sites named: {', '.join(s['new_sites'])}" if s["new_sites"] else ""
    return f"{study} of {show_date(file, s['date'])}: the report states {s['status']}{sites}"


def findings(file: PatientFile) -> list[Finding]:
    return [Finding(f"img:{s['entry_id']}:read", _what(file, s) + ".", OBSERVED, "imaging",
                    (s["entry_id"],), {"value": s["status"]})
            for s in studies(file) if s["status"]]


def alerts(file: PatientFile) -> list[Alert]:
    shown = [s for s in studies(file) if s["status"] == "progression"]
    if not shown:
        return []
    s = next((x for x in reversed(shown) if x["date"]), shown[-1])
    return [Alert(_what(file, s), OBSERVED, PROGRESSION, None, s["date"], "moderate",
                  "Read from the report's sentences by text rules, with negated and hedged "
                  "sentences set aside; the report itself is the record.",
                  3, ("imaging", s["entry_id"]))]


def summary(file: PatientFile) -> dict:
    rows = studies(file)
    if not rows:
        return {"headline": "No imaging", "lines": [], "count": 0}
    read = [s for s in rows if s["status"]]
    latest = f"latest stated read: {read[-1]['status']}" if read else "no stated read"
    return {"headline": f"{count(len(rows), 'study', 'studies')}, {latest}",
            "lines": [f.text for f in findings(file)], "count": len(rows)}


def methods() -> list[dict]:
    return [{"rule": "what each report states (progression, response or stable), negated and "
                     "hedged sentences set aside", "source": None, "status": IMPLEMENTED,
             "applies_to": "every cancer"},
            {"rule": f"an alert from {PROGRESSION}", "source": None, "status": IMPLEMENTED,
             "applies_to": "every cancer"}]


WORKBENCH = register(Workbench(
    key="imaging", title="Imaging", kinds=("imaging",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.imaging:render"))
