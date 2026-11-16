"""Evidence: what public sources say about what the file holds (CIViC, ClinicalTrials.gov,
Ensembl VEP, PubMed), saved in the file as evidence entries. Every item is a lead from the
literature, labeled hypothesis, for clinician review: never a recommendation."""

from __future__ import annotations

from tumorkit.evidence import SOURCES
from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    LITERATURE,
    Finding,
    PatientFile,
    Source,
    count,
)
from tumorkit.workbench import Workbench, register

OTHER = "not tied to a variant or the cancer"


def _text(d: dict, key: str) -> str:
    value = d.get(key)
    return value.strip() if isinstance(value, str) else ""


def items(file: PatientFile) -> list:
    """The active evidence entries that have a source, a ref and a statement (a hand-edited
    entry without them is left out)."""
    return [e for e in file.active if e.kind == "evidence" and isinstance(e.details, dict)
            and all(_text(e.details, k) for k in ("source", "ref", "statement"))]


def about(e) -> str:
    """What an item is about, as its group's title: the variant, else the cancer."""
    on = e.details.get("about")
    on = on if isinstance(on, dict) else {}
    gene, change, cancer = (_text(on, k) for k in ("gene", "change", "cancer"))
    if gene:
        return f"{gene} {change}".strip()
    return f"{cancer} (the file's cancer)" if cancer else OTHER


def source_name(e) -> str:
    key = _text(e.details, "source")
    return SOURCES[key].ABOUT["name"] if key in SOURCES else key


def groups(file: PatientFile) -> dict[str, list]:
    """Items by what they are about, variants first in the order first saved, the cancer and
    the rest after."""
    out: dict[str, list] = {}
    for e in items(file):
        out.setdefault(about(e), []).append(e)
    return dict(sorted(out.items(), key=lambda kv: kv[0].endswith("(the file's cancer)")
                       or kv[0] == OTHER))


def findings(file: PatientFile) -> list[Finding]:
    """One hypothesis per item, keyed ``evidence:<source>:<ref>``; an item saved twice (a hand
    edit) is one finding naming both entries."""
    out: dict[str, Finding] = {}
    for label, rows in groups(file).items():
        for e in rows:
            d = e.details
            key = f"evidence:{_text(d, 'source')}:{_text(d, 'ref')}"
            if key in out:
                out[key] = Finding(out[key].key, out[key].text, HYPOTHESIS, "evidence",
                                   out[key].entry_ids + (e.id,), out[key].detail)
                continue
            level = f", level {_text(d, 'level')}" if _text(d, "level") else ""
            out[key] = Finding(
                key, f"{source_name(e)} {_text(d, 'ref')}{level} on {label}: "
                     f"{_text(d, 'statement')[:300]}",
                HYPOTHESIS, "evidence", (e.id,),
                {"about": label, "source": _text(d, "source"), "url": _text(d, "url"),
                 "fetched": _text(d, "fetched")})
    return list(out.values())


def alerts(file: PatientFile) -> list:
    """None: what a source says is a lead to read, not something the record shows."""
    return []


def summary(file: PatientFile) -> dict:
    found = groups(file)
    n = sum(len(rows) for rows in found.values())
    if not n:
        return {"headline": "No evidence looked up", "lines": [], "count": 0}
    lines = []
    for label, rows in found.items():
        per = {}
        for e in rows:
            per[source_name(e)] = per.get(source_name(e), 0) + 1
        lines.append(f"{label}: " + ", ".join(f"{k} {v}" for k, v in per.items()))
    return {"headline": f"{count(n, 'evidence item', 'evidence items')} on "
                        f"{count(len(found), 'topic', 'topics')}, for clinician review",
            "lines": lines, "count": n}


def methods() -> list[dict]:
    """Each source with its license and what it sends."""
    return [{"rule": f"{m.ABOUT['name']}: lists what it holds, as a hypothesis; sends "
                     f"{m.ABOUT['sends']}",
             "source": Source(LITERATURE, f"{m.ABOUT['name']} ({m.ABOUT['url']}); license: "
                                          f"{m.ABOUT['license']}"),
             "status": IMPLEMENTED, "applies_to": "every cancer"} for m in SOURCES.values()]


WORKBENCH = register(Workbench(
    key="evidence", title="Evidence", kinds=("evidence",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.evidence:render"))
