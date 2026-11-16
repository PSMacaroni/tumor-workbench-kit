"""The tools a language model may call over one patient file.

Plain JSON in, plain JSON out, one JSON Schema per tool, so a vendor's tool calling, a web API
or an MCP server can sit on the same registry. Every tool reads through the kit's own functions
(the workbenches' findings and alerts, ``timeline.events``, ``timeline.diff``), so a tool can
never say something the app does not.

Every result has ``tool`` and ``refs``: what it rests on. A ref is an entry id (``e0025``), a
finding key or an alert key, ``profile:<field>`` or ``version:<n>``. Each item in a result that
can be cited has its own ``ref`` and its ``evidence`` label (observed, model inference or
hypothesis), and ``entry_ids`` when it rests on entries.

Results hold derived facts only: no attachment, no whole document, no file name or author, and
every string is cut to ``CUT`` characters (a fact's own sentence fits). A ``search`` snippet can
come from a document's text: a short stretch around the match, never the document. A result
never echoes the model's arguments back, so a note cannot ground a name the model made up by
asking for it. An entry a hand-edited file holds with fields of the wrong type is skipped (the
timeline lists it under ``skipped``) rather than failing the tool.
"""

from __future__ import annotations

import json
import math
from collections.abc import Callable
from dataclasses import dataclass, replace

from tumorkit import timeline
from tumorkit import workbench as registry
from tumorkit.model import (
    HYPOTHESIS,
    OBSERVED,
    REFERENCE_KINDS,
    Alert,
    Entry,
    Finding,
    PatientFile,
    by_date,
    day_of,
    is_date,
)

CUT = 300          # characters of any string in a result
QUOTE = 40         # characters of the model's own text quoted in an error
MAX_MATCHES = 25   # entries a search returns
SKIP_DETAILS = ("text", "attachment")  # a whole document, a stored file's path


@dataclass(frozen=True)
class Tool:
    name: str
    description: str
    parameters: dict   # a JSON Schema object
    fn: Callable       # (file, **args) -> dict


def _cut(text: str) -> str:
    return text if len(text) <= CUT else text[:CUT - 1] + "…"


def _plain(x):
    """``x`` as plain JSON: strings cut, tuples as lists, a non-finite number as None."""
    if x is None or isinstance(x, bool):
        return x
    if isinstance(x, int):
        return x
    if isinstance(x, float):
        return x if math.isfinite(x) else None
    if isinstance(x, dict):
        return {_cut(str(k)): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    return _cut(str(x))


def _entry(file: PatientFile, e: Entry) -> dict:
    gone = any(e.id in v.withdrawn for v in file.versions)
    return {"ref": e.id, "evidence": HYPOTHESIS if e.kind in REFERENCE_KINDS else OBSERVED,
            "entry_ids": [e.id], "kind": e.kind, "name": e.name, "result": e.result,
            "date": e.date, "day": day_of(file, e.date), "end_date": e.end_date,
            "status": e.status, "version": file.version_of(e.id), "withdrawn": gone}


def _finding(f: Finding) -> dict:
    return {"ref": f.key, "evidence": f.evidence, "workbench": f.workbench, "text": f.text,
            "entry_ids": list(f.entry_ids), "detail": f.detail}


def _alert(a: Alert) -> dict:
    wb, entry_id = a.opens if isinstance(a.opens, (list, tuple)) and len(a.opens) == 2 else ("", "")
    threshold = None if a.threshold is None else {"kind": a.threshold.kind,
                                                  "cite": a.threshold.cite}
    return {"ref": a.key or f"alert:{entry_id}", "evidence": a.evidence, "what": a.what,
            "rule": a.rule, "threshold": threshold, "date": a.date, "trust": a.trust,
            "why_trust": a.why_trust, "consequence": a.consequence, "workbench": wb,
            "entry_ids": [entry_id] if entry_id else []}


def _field(key: str, value) -> dict:
    return {"ref": f"profile:{key}", "evidence": OBSERVED, "field": key, "value": value}


def _refs(x, out: list) -> list:
    """Every ``ref`` and ``entry_ids`` in a result, in order, once each."""
    if isinstance(x, dict):
        if isinstance(x.get("ref"), str):
            out.append(x["ref"])
        out.extend(i for i in x.get("entry_ids", []) if isinstance(i, str))
        for v in x.values():
            _refs(v, out)
    elif isinstance(x, list):
        for v in x:
            _refs(v, out)
    return out


# --- the tools ------------------------------------------------------------------------------

def profile(file: PatientFile) -> dict:
    return {"file": {"id": file.id, "cancer": file.cancer, "kind": file.kind,
                     "dates": file.dates, "versions": len(file.versions)},
            "fields": [_field(k, v) for k, v in file.profile.items()]}


def events(file: PatientFile, start: str | None = None, end: str | None = None) -> dict:
    for label, d in (("start", start), ("end", end)):
        if d is not None and not is_date(d):
            raise ValueError(f"{label}: a date like 2026-03-14 is needed")
    sound = tuple(e for e in file.entries if _sound(e))
    rows = []
    for row in timeline.events(replace(file, entries=sound)):
        d = row["date"]
        if (start or end) and (d is None or (start and d < start) or (end and d > end)):
            continue
        rows.append({**_entry(file, file.entry(row["entry_id"])), "lane": row["lane"]})
    skipped = [str(e.id)[:QUOTE] for e in file.active if not _sound(e)]
    return {"entries": rows, **({"skipped": skipped} if skipped else {})}


def _sound(e: Entry) -> bool:
    """An entry whose fields have the types the timeline sorts and shows (a hand-edited file
    may hold one that does not)."""
    return (all(isinstance(x, str) for x in (e.id, e.kind, e.name, e.result))
            and all(x is None or is_date(x) for x in (e.date, e.end_date)))


def findings(file: PatientFile, workbench: str | None = None) -> dict:
    if workbench is None:
        found = timeline.all_findings(file)
    else:
        benches = registry.load_all()
        if workbench not in benches:
            raise ValueError(f"workbench: not one of {', '.join(benches)}")
        found = benches[workbench].findings(file)
    return {"findings": [_finding(f) for f in found]}


def alerts(file: PatientFile) -> dict:
    return {"alerts": [_alert(a) for a in timeline.all_alerts(file)]}


def entry(file: PatientFile, id: str) -> dict:
    e = file.entry(id)
    if e is None:
        raise ValueError("id: no entry with this id in the file")
    details = e.details if isinstance(e.details, dict) else {}
    return {"entry": {**_entry(file, e),
                      "details": {k: v for k, v in details.items() if k not in SKIP_DETAILS}}}


def versions(file: PatientFile) -> dict:
    return {"versions": [{"ref": f"version:{v.n}", "evidence": OBSERVED, "n": v.n,
                          "created": v.created, "event": v.event,
                          "entry_ids": list(v.entry_ids), "withdrawn": list(v.withdrawn),
                          "profile_fields": sorted(v.profile)} for v in file.versions]}


def compare_versions(file: PatientFile, a: int, b: int) -> dict:
    d = timeline.diff(file, a, b)  # a ValueError names the versions the file has
    fb = file.at(d["b"])
    return {
        "a": d["a"], "b": d["b"], "summary": timeline.summary_line(d),
        "entries_added": [_entry(fb, e) for e in d["entries_added"]],
        "entries_withdrawn": [_entry(fb, e) for e in d["entries_withdrawn"]],
        "findings_added": [_finding(f) for f in d["findings_added"]],
        "findings_removed": [_finding(f) for f in d["findings_removed"]],
        "findings_changed": [{"ref": c["after"].key, "evidence": c["after"].evidence,
                              "before": c["before"].text, "after": c["after"].text,
                              "delta": c["delta"], "beyond_uncertainty": c["beyond_uncertainty"],
                              "entry_ids": list(c["after"].entry_ids)}
                             for c in d["findings_changed"]],
        "alerts_raised": [_alert(x) for x in d["alerts_raised"]],
        "alerts_cleared": [_alert(x) for x in d["alerts_cleared"]],
        "profile_changed": [{**_field(k, v["after"]), "before": v["before"]}
                            for k, v in d["profile_changed"].items()]}


def _texts(x, path: str):
    """(where, text) for every string in an entry's details."""
    if isinstance(x, str):
        yield path, x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield from _texts(v, f"{path}.{k}")
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            yield from _texts(v, f"{path}[{i}]")


def search(file: PatientFile, text: str) -> dict:
    q = text.strip().lower()
    if len(q) < 2:
        raise ValueError("text: at least two characters")
    hits = []
    for e in by_date(e for e in file.active if _sound(e)):
        details = e.details if isinstance(e.details, dict) else {}
        details = {k: v for k, v in details.items() if k != "attachment"}  # a stored file's path
        fields = [("name", e.name), ("result", e.result), *_texts(details, "details")]
        for where, s in fields:
            i = s.lower().find(q)
            if i >= 0:
                snippet = s[max(0, i - 60): i + len(q) + 60]
                hits.append({**_entry(file, e), "matched": where, "snippet": snippet})
                break
    return {"total": len(hits), "matches": hits[:MAX_MATCHES]}


def _schema(properties: dict | None = None, required: tuple = ()) -> dict:
    return {"type": "object", "properties": properties or {}, "required": list(required),
            "additionalProperties": False}


_DATE = {"type": "string", "description": "an ISO date such as 2026-03-14", "maxLength": 10}
_VERSION = {"type": "integer", "minimum": 1}

TOOLS: dict[str, Tool] = {t.name: t for t in (
    Tool("profile", "The file's profile as recorded (sex, birth year, diagnosis, stage, "
         "biomarkers), its cancer, its kind (synthetic, public or local) and how many versions "
         "it has. Evidence: observed.", _schema(), profile),
    Tool("timeline", "The file's active entries in date order (tests, treatment, events), "
         "optionally only those dated from start to end. Evidence: observed.",
         _schema({"start": _DATE, "end": _DATE}), events),
    Tool("findings", "What the workbenches found, each with its evidence label and the entries "
         "it rests on, optionally from one workbench only.",
         _schema({"workbench": {"type": "string", "maxLength": 40}}),
         findings),
    Tool("alerts", "What needs a clinician's attention, each with its rule, the source of its "
         "threshold, its trust and its evidence label.", _schema(), alerts),
    Tool("entry", "One entry by its id (such as e0025): its fields and details, without the text "
         "of a document or a stored file.",
         _schema({"id": {"type": "string", "maxLength": 40}}, ("id",)), entry),
    Tool("versions", "Every version of the file: when, what arrived or was withdrawn, and which "
         "profile fields it set.", _schema(), versions),
    Tool("compare_versions", "What changed between versions a and b: entries added and "
         "withdrawn, findings new, changed and gone, alerts raised and cleared, profile fields.",
         _schema({"a": _VERSION, "b": _VERSION}, ("a", "b")), compare_versions),
    Tool("search", "Active entries whose name, result or details contain the text (any case), "
         f"with a short snippet around it; at most {MAX_MATCHES}.",
         _schema({"text": {"type": "string", "maxLength": 200}}, ("text",)), search),
)}


def schemas() -> list[dict]:
    """Each tool as name, description and parameters: the shape vendors accept."""
    return [{"name": t.name, "description": t.description, "parameters": t.parameters}
            for t in TOOLS.values()]


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


_TYPES = {"string": lambda x: isinstance(x, str),
          "integer": lambda x: isinstance(x, int) and not isinstance(x, bool),
          "number": _finite,
          "boolean": lambda x: isinstance(x, bool)}


def _problem(schema: dict, args) -> str | None:
    """Why ``args`` do not fit ``schema`` (required, types, enums, bounds), or None."""
    if not isinstance(args, dict):
        return "args: a JSON object is needed"
    props = schema.get("properties", {})
    for key in schema.get("required", []):
        if key not in args:
            return f"{key}: missing"
    for key, value in args.items():
        if key not in props:
            return f"{str(key)[:QUOTE]!r}: not an argument of this tool"
        p = props[key]
        if not _TYPES[p["type"]](value):
            return f"{key}: {p['type']} is needed"
        if "enum" in p and value not in p["enum"]:
            return f"{key}: one of {', '.join(map(str, p['enum']))}"
        if "minimum" in p and value < p["minimum"]:
            return f"{key}: at least {p['minimum']}"
        if "maximum" in p and value > p["maximum"]:
            return f"{key}: at most {p['maximum']}"
        if "maxLength" in p and len(value) > p["maxLength"]:
            return f"{key}: at most {p['maxLength']} characters"
    return None


def call(file: PatientFile, name, args) -> dict:
    """Run one tool. Never raises: an unknown tool, bad args or a tool that fails on this file
    come back as ``{"error": ...}`` so the model can correct itself."""
    tool = TOOLS.get(name) if isinstance(name, str) else None
    if tool is None:
        return {"tool": str(name)[:QUOTE], "error": f"unknown tool {str(name)[:QUOTE]!r}; the "
                f"tools are {', '.join(TOOLS)}", "refs": []}
    problem = _problem(tool.parameters, args)
    if problem:
        return {"tool": name, "error": problem, "refs": []}
    try:
        out = _plain(tool.fn(file, **args))
        out = {"tool": name, **out, "refs": list(dict.fromkeys(_refs(out, [])))}
        json.dumps(out, allow_nan=False)
    except ValueError as err:
        return {"tool": name, "error": str(err)[:CUT], "refs": []}
    except Exception as err:  # noqa: BLE001  a hand-edited file a workbench cannot read
        return {"tool": name, "error": f"{name} failed on this file ({type(err).__name__})",
                "refs": []}
    return out
