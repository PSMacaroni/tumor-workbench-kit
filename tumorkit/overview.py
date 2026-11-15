"""The overview of a file: one card per workbench and the attention queue across them."""

from __future__ import annotations

from tumorkit import timeline, workbench
from tumorkit.model import TRUST, Alert, PatientFile

QUEUE_ORDER = (
    "Alerts are ordered by consequence (3 changes the picture of the disease, 2 may change care, "
    "1 asks for a look) times a trust weight ("
    + ", ".join(f"{k} {v:g}" for k, v in TRUST.items())
    + "), newest first among equals. These weights are placeholders, not a validated score.")


def cards(file: PatientFile) -> list[dict]:
    """One card per registered workbench, in ``WORKBENCHES`` order."""
    out = []
    for wb in workbench.load_all().values():
        s = wb.summary(file)
        out.append({"key": wb.key, "title": wb.title, "status": wb.status,
                    "headline": s["headline"], "lines": s["lines"], "count": s["count"]})
    return out


def queue(file: PatientFile) -> list[Alert]:
    """Every alert, highest priority first, then newest first (undated last)."""
    newest = sorted(timeline.all_alerts(file), key=lambda a: a.date or "", reverse=True)
    return sorted(newest, key=lambda a: a.priority, reverse=True)
