"""Evidence: what public sources say about what the file holds (CIViC, ClinicalTrials.gov,
Ensembl VEP, PubMed), saved in the file as evidence entries, for clinician review: never a
recommendation. An item from CIViC, the trials registry or PubMed is a lead from the literature,
labeled hypothesis; a predicted effect from Ensembl VEP is another model's prediction, labeled
model inference, with each predictor's own call and score as its uncertainty."""

from __future__ import annotations

import math

from tumorkit.evidence import SOURCES
from tumorkit.evidence.civic import LEVELS
from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    Finding,
    PatientFile,
    Source,
    count,
)
from tumorkit.workbench import Workbench, register

OTHER = "not tied to a variant or the cancer"
LABELS = {"vep": INFERENCE}  # every other source: HYPOTHESIS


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


def _finite(x) -> bool:
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return False
    try:
        return math.isfinite(x)
    except OverflowError:  # an int too large for a float
        return False


def label(source: str) -> str:
    """The evidence label of a source's items: model inference for VEP, else hypothesis."""
    return LABELS.get(source, HYPOTHESIS)


def predictors(e) -> dict:
    """A VEP item's predictors, ``{name: {"call", "score"}}``, the valid ones only."""
    scores = e.details.get("scores")
    out = {}
    for name, v in (scores.items() if isinstance(scores, dict) else ()):
        if isinstance(name, str) and isinstance(v, dict):
            score = v.get("score")
            out[name] = {"call": _text(v, "call"), "score": score if _finite(score) else None}
    return out


def _profile_note(d: dict) -> str:
    """For a CIViC item whose profile is not exactly the variant asked for: which profile, or
    that CIViC gave none."""
    m, profile = _text(d, "match"), _text(d, "profile")
    if _text(d, "source") == "civic" and not profile:
        return " (profile not given)"
    return f" ({m}: {profile})" if m in ("compound profile", "another profile") else ""


def particulars(e) -> str:
    """The fields a reader needs to judge an item, by source, as one line of plain text."""
    d, source = e.details, _text(e.details, "source")
    if source == "civic":
        level, profile, m = _text(d, "level"), _text(d, "profile"), _text(d, "match")
        flag = f" ({m})" if m in ("compound profile", "another profile") else ""
        parts = [f"profile: {profile}{flag}" if profile else "profile not given",
                 f"disease: {_text(d, 'disease')}" if _text(d, "disease") else "",
                 f"level {level}: {LEVELS[level]}" if level in LEVELS else "",
                 _text(d, "citation")]
    elif source == "trials":
        conditions = d.get("conditions")
        named = ([c for c in conditions if isinstance(c, str)]
                 if isinstance(conditions, list) else [])
        parts = [f"conditions: {'; '.join(named)}" if named else "conditions: not given",
                 f"registry data of {_text(d, 'data_timestamp')}"
                 if _text(d, "data_timestamp") else ""]
    elif source == "vep":
        parts = [f"{name} {v['call'].replace('_', ' ') or 'no call'}"
                 + (f" {v['score']:g}" if v["score"] is not None else "")
                 for name, v in predictors(e).items()] or ["no predictor scores"]
    else:
        parts = []
    return " · ".join(p for p in parts if p)


def groups(file: PatientFile) -> dict[str, list]:
    """Items by what they are about, variants first in the order first saved, the cancer and
    the rest after."""
    out: dict[str, list] = {}
    for e in items(file):
        out.setdefault(about(e), []).append(e)
    return dict(sorted(out.items(), key=lambda kv: kv[0].endswith("(the file's cancer)")
                       or kv[0] == OTHER))


def findings(file: PatientFile) -> list[Finding]:
    """One finding per item, keyed ``evidence:<source>:<ref>``: a hypothesis, or a model
    inference for VEP with its predictors as ``detail["uncertainty"]``. A CIViC item whose
    profile is a compound of the variant, or another profile, says so. An item saved twice (a
    hand edit) is one finding naming both entries."""
    out: dict[str, Finding] = {}
    for topic, rows in groups(file).items():
        for e in rows:
            d, source = e.details, _text(e.details, "source")
            key = f"evidence:{source}:{_text(d, 'ref')}"
            if key in out:
                f = out[key]
                out[key] = Finding(f.key, f.text, f.evidence, "evidence", f.entry_ids + (e.id,),
                                   f.detail)
                continue
            level = f", level {_text(d, 'level')}" if _text(d, "level") else ""
            disease = f" in {_text(d, 'disease')}" if _text(d, "disease") else ""
            detail = {"about": topic, "source": source, "url": _text(d, "url"),
                      "fetched": _text(d, "fetched")}
            if source == "vep":
                detail["uncertainty"] = predictors(e)
            out[key] = Finding(
                key, f"{source_name(e)} {_text(d, 'ref')}{level} on {topic}{_profile_note(d)}"
                     f"{disease}: {_text(d, 'statement')[:300]}",
                label(source), "evidence", (e.id,), detail)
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
    return [{"rule": f"{m.ABOUT['name']}: lists what it holds, as a {label(key)}; sends "
                     f"{m.ABOUT['sends']}",
             "source": Source(LITERATURE, f"{m.ABOUT['name']} ({m.ABOUT['url']}); license: "
                                          f"{m.ABOUT['license']}"),
             "status": IMPLEMENTED, "applies_to": "every cancer"}
            for key, m in SOURCES.items()]


WORKBENCH = register(Workbench(
    key="evidence", title="Evidence", kinds=("evidence",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.evidence:render"))
