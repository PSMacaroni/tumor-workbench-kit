"""Documents: reports and notes, the facts found in them with the sentence behind each, and facts
that two documents state differently."""

from __future__ import annotations

from tumorkit.model import (
    IMPLEMENTED,
    OBSERVED,
    QUEUED,
    Alert,
    Finding,
    PatientFile,
    by_date,
    count,
    show_date,
)
from tumorkit.workbench import Workbench, register

KINDS = ("document", "pathology")
CONFLICT = "the same fact stated with different values in two documents"


def _documents(file: PatientFile) -> list:
    return by_date(e for e in file.active if e.kind in KINDS)


def _title(file: PatientFile, entry_id: str) -> str:
    e = file.entry(entry_id)
    return e.details.get("doc_type") or e.name


def facts(file: PatientFile) -> list[dict]:
    """Every fact in every document, in the documents' date order."""
    return [{"name": f["name"], "value": f["value"], "sentence": f.get("sentence", ""),
             "entry_id": e.id, "date": e.date}
            for e in _documents(file) for f in e.details.get("facts", [])]


def _same(value) -> str:
    return str(value).strip().lower()


def _by_name(file: PatientFile) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for f in facts(file):
        out.setdefault(f["name"], []).append(f)
    return out


def conflicts(file: PatientFile) -> list[dict]:
    """Facts stated with different values in two or more documents."""
    return [{"name": name, "values": [{"value": f["value"], "entry_id": f["entry_id"],
                                       "date": f["date"]} for f in rows]}
            for name, rows in _by_name(file).items()
            if len({_same(f["value"]) for f in rows}) > 1
            and len({f["entry_id"] for f in rows}) > 1]


def _newest(rows: list[dict]) -> dict:
    return next((r for r in reversed(rows) if r["date"]), rows[-1])


def _stated(file: PatientFile, rows: list[dict]) -> str:
    return "; ".join(f"{r['value']} in the {_title(file, r['entry_id'])} of "
                     f"{show_date(file, r['date'])}" for r in rows)


def findings(file: PatientFile) -> list[Finding]:
    out = []
    for name, rows in _by_name(file).items():
        f = _newest(rows)
        quote = f' "{f["sentence"]}"' if f["sentence"] else ""
        out.append(Finding(
            f"doc:{name}", f"{name}: {f['value']}, stated in the {_title(file, f['entry_id'])} "
            f"of {show_date(file, f['date'])}.{quote}",
            OBSERVED, "documents", (f["entry_id"],), {"value": f["value"]}))
    for c in conflicts(file):
        out.append(Finding(
            f"doc:{c['name']}:conflict",
            f"The documents disagree on {c['name']}: {_stated(file, c['values'])}.",
            OBSERVED, "documents", tuple(dict.fromkeys(v["entry_id"] for v in c["values"]))))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    out = []
    for c in conflicts(file):
        last = _newest(c["values"])
        out.append(Alert(
            f"The documents disagree on {c['name']}: {_stated(file, c['values'])}",
            OBSERVED, CONFLICT, None, last["date"], "strong",
            "Each value is quoted from its document; which one holds needs a person to check.",
            1, ("documents", last["entry_id"]), f"doc:{c['name']}:conflict"))
    return out


def summary(file: PatientFile) -> dict:
    docs = _documents(file)
    if not docs:
        return {"headline": "No documents", "lines": [], "count": 0}
    waiting = [e for e in docs if e.status == QUEUED]
    lines = [f.text for f in findings(file)] + [
        f"The {e.details.get('doc_type') or e.name} of {show_date(file, e.date)} is waiting for a "
        f"reader: {e.details.get('queued_reason') or 'no text found'}." for e in waiting]
    return {"headline": f"{count(len(docs), 'document', 'documents')}, "
                        f"{count(len(facts(file)), 'fact', 'facts')}, "
                        f"{len(conflicts(file))} stated differently",
            "lines": lines, "count": len(docs)}


def methods() -> list[dict]:
    return [{"rule": CONFLICT, "source": None, "status": IMPLEMENTED,
             "applies_to": "every cancer"}]


WORKBENCH = register(Workbench(
    key="documents", title="Documents", kinds=KINDS, status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.documents:render"))
