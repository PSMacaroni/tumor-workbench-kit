"""Across the patient files (docs/cohort.md): one row per patient for a worklist, a search over
every file, the files most like one file, and where one file's latest lab value sits among
comparable files.

These are lookups over what the files record, not models: every result says what matched, and
nothing here is a prognosis or a statistic on outcomes. A synthetic file is compared only with
synthetic files, so a hand-written value never enters a real patient's comparison. Alerts come
from whatever workbenches are registered when a function runs (``overview.queue``).
"""

from __future__ import annotations

import math
import statistics
from collections import Counter

from tumorkit import overview
from tumorkit.model import FILE_KINDS, KINDS, PLACEHOLDER, PatientFile, Source, by_date, count
from tumorkit.workbench import labs

LOOKUP = "a lookup on what the files record, not a model"
MAX_QUERY = 200   # longer queries are refused (an empty result), not searched
SNIPPET = 120     # characters of text around a match, ellipses included
MIN_GROUP = 5     # files that must compare before a position is given
NOT_RECORDED = "not recorded"
# ponytail: hand-picked weights, one count per shared item; weights tuned on outcomes need data
# and a later wave
WEIGHTS = {"cancer": 3, "stage": 2, "variant": 2, "gene": 1, "lab flag": 1, "treatment": 1,
           "fact": 1}
WEIGHTS_SOURCE = Source(PLACEHOLDER, "similar files: weights chosen by hand, not tuned or "
                                     "validated")
SIMILAR_NOTE = (f"Similar files: {LOOKUP}. The score adds a weight for each item two files share "
                "(" + ", ".join(f"{k} {v}" for k, v in WEIGHTS.items()) + "); the weights are "
                "placeholders. It says which files look alike on these items, nothing about how "
                "either patient will do.")


def _text(value) -> str | None:
    """A profile value as one line of text; None when empty or not text or a finite number."""
    if isinstance(value, str):
        return " ".join(value.split()) or None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        return str(value) if math.isfinite(value) else None
    except (OverflowError, ValueError):  # an int too large for a float, or for str()
        return None


def _str(value) -> str:
    return value if isinstance(value, str) else ""


def _items(value) -> list[dict]:
    """The objects in a list read from ``details``; anything else is none."""
    return [x for x in value if isinstance(x, dict)] if isinstance(value, (list, tuple)) else []


def load(store) -> list[PatientFile]:
    """Every file in the store that can be read, in id order. The others are skipped;
    ``store.problems()`` says why each cannot be read."""
    out = []
    for file_id in store.ids():
        try:
            out.append(store.load(file_id))
        except (ValueError, KeyError, OSError):
            continue
    return out


def latest_labs(file: PatientFile) -> dict[str, dict]:
    """Each analyte's latest value (dated values before undated, as the labs workbench reads it):
    {analyte: {value, unit, flag, date}}."""
    out = {}
    for analyte, points in labs.series(file).items():
        p = ([x for x in points if x["date"]] or points)[-1]
        out[analyte] = {"value": p["value"], "unit": p["unit"], "flag": p["flag"],
                        "date": p["date"]}
    return out


def row(file: PatientFile, queue=None) -> dict:
    """One file's worklist row, plain JSON types only. ``alerts`` is None and ``problem`` says
    why when a workbench cannot read the file; the row is still given. ``queue``: the file's
    ``overview.queue`` when the caller has it already (each workbench then runs once)."""
    problem = None
    if queue is None:
        try:
            queue = overview.queue(file)
        except Exception as err:  # one file a workbench cannot read stops no other row
            queue = []
            problem = f"a workbench cannot read it ({type(err).__name__}: {str(err)[:40]})"
    active = file.active
    kinds = Counter(e.kind for e in active)
    top = queue[0] if queue else None
    profile = file.profile
    return {"id": file.id, "title": file.title, "cancer": file.cancer, "kind": file.kind,
            "stage": _text(profile.get("stage")), "diagnosis": _text(profile.get("diagnosis")),
            "versions": len(file.versions),
            "last_date": max((e.date for e in active if e.date), default=None),
            "counts": {k: kinds[k] for k in KINDS if kinds[k]},
            "alerts": None if problem else len(queue),
            "top_alert": top.what if top else None,
            "top_consequence": top.consequence if top else None,
            "labs": latest_labs(file), "problem": problem}


def table(files) -> list[dict]:
    """One ``row`` per file, in the order given."""
    return [row(f) for f in files]


def strip(files, rows=None) -> dict:
    """The counts across files: how many, by cancer, by stage, how many with open alerts, how
    many a workbench cannot read, and how many of each kind (synthetic, public, local).
    ``rows``: the files' ``table``, when the caller has it (each workbench then runs once)."""
    rows = table(files) if rows is None else rows
    kinds = Counter(r["kind"] for r in rows)
    return {"files": len(rows),
            "by_cancer": dict(sorted(Counter(r["cancer"] for r in rows).items())),
            "by_stage": dict(sorted(Counter(r["stage"] or NOT_RECORDED for r in rows).items())),
            "with_alerts": sum(bool(r["alerts"]) for r in rows),
            "problems": sum(r["problem"] is not None for r in rows),
            **{k: kinds[k] for k in FILE_KINDS}}


# ------------------------------------------------------------------------------------- search

def _profile_fields(profile: dict):
    """(what, text) for each profile value: text, a number, a list of them, or an object of
    them (biomarkers, as "ER: positive")."""
    for key, value in profile.items():
        if isinstance(value, dict):
            text = "; ".join(f"{k}: {t}" for k, v in value.items() if (t := _text(v)))
        elif isinstance(value, list):
            text = ", ".join(t for v in value if (t := _text(v)))
        else:
            text = _text(value) or ""
        if text:
            yield f"profile {key}", text


def _entry_fields(e):
    """(what, text) for each searchable part of an entry, every type checked: a hand-edited
    file holds what it holds."""
    yield "name", e.name
    if e.result:
        yield "result", e.result
    d = e.details
    for f in _items(d.get("facts")):
        name = _str(f.get("name"))
        yield (f"fact {name}".strip(),
               f"{name}: {_str(f.get('value'))}. {_str(f.get('sentence'))}")
    for v in _items(d.get("variants")):
        yield "variant", f"{_str(v.get('gene'))} {_str(v.get('change'))}"
    read = d.get("read")
    if isinstance(read, dict):
        sites = read.get("new_sites")
        sites = [s for s in sites if isinstance(s, str)] if isinstance(sites, (list, tuple)) else []
        yield "imaging read", " ".join([_str(read.get("status")), *sites])


def _snippet(text: str, at: int, n: int) -> str:
    """At most ``SNIPPET`` characters of ``text`` around the match at ``at`` of length ``n``."""
    if len(text) <= SNIPPET:
        return text
    width = SNIPPET - 2  # room for an ellipsis at each end
    start = max(0, min(at + n // 2 - width // 2, len(text) - width))
    end = start + width
    return ("…" if start else "") + text[start:end] + ("…" if end < len(text) else "")


def search(files, query, *, kinds=None, limit=50) -> list[dict]:
    """Every place ``query`` appears (case-insensitive, as plain text, not a pattern) in entry
    names and results, facts, variant genes and changes, imaging reads and profile values:
    {file, entry (an id or "profile"), kind, matched, snippet}, files in the order given, the
    profile first, then entries by date, at most ``limit``. ``kinds`` (a kind, or a list, tuple
    or set of them) keeps only those entry kinds ("profile" for the profile); anything else is
    no filter. An empty query or one over ``MAX_QUERY`` characters
    finds nothing."""
    if (not isinstance(query, str) or len(query) > MAX_QUERY
            or not isinstance(limit, int) or isinstance(limit, bool) or limit < 1):
        return []
    q = " ".join(query.split()).casefold()
    if not q:
        return []
    if isinstance(kinds, str):
        wanted = {kinds}
    elif isinstance(kinds, (list, tuple, set, frozenset)):
        wanted = {x for x in kinds if isinstance(x, str)}
    else:
        wanted = None  # None, or something that is not a list of kinds: no filter
    hits = []
    for f in files:
        fields = []
        if wanted is None or "profile" in wanted:
            fields += [("profile", "profile", w, t) for w, t in _profile_fields(f.profile)]
        for e in by_date(f.active):
            if wanted is None or e.kind in wanted:
                fields += [(e.id, e.kind, w, t) for w, t in _entry_fields(e)]
        for entry_id, kind, what, text in fields:
            text = " ".join(text.split())
            folded = text.casefold()
            at = folded.find(q)
            if at < 0:
                continue
            if len(folded) != len(text):
                at = 0  # ponytail: casefold changed the length (ß to ss); the snippet starts at 0
            hits.append({"file": f.id, "entry": entry_id, "kind": kind, "matched": what,
                         "snippet": _snippet(text, at, len(q))})
            if len(hits) >= limit:
                return hits
    return hits


# -------------------------------------------------------------------------------- similarity

def _comparable(a: PatientFile, b: PatientFile) -> bool:
    """Synthetic files are compared only with synthetic files; public and local together."""
    return (a.kind == "synthetic") == (b.kind == "synthetic")


def _norm(text: str) -> str:
    return " ".join(text.split()).casefold()


def features(file: PatientFile) -> dict[str, dict[str, str]]:
    """What ``similar`` compares, per feature in ``WEIGHTS``: {matched form: shown form}. Text is
    matched without case or extra spaces: the cancer, the profile's stage, each variant as gene
    plus change and each gene, each analyte whose latest value is high or low, each drug of
    each course as the treatment workbench reads it (a brand name, an abbreviation and a regimen
    acronym as their generic drugs; the course's name when no drug was read), and each
    documented fact as name plus value, leaving out the facts that belong to one specimen
    (``documents.MANY``: a tumor size, a margin, a node count)."""
    from tumorkit.workbench import treatment  # the kit's one reading of a course's drugs
    from tumorkit.workbench.documents import MANY

    active = file.active
    variants = [(_str(v.get("gene")).strip(), _str(v.get("change")).strip())
                for e in active if e.kind == "sequencing"
                for v in _items(e.details.get("variants"))]
    stage = _text(file.profile.get("stage"))
    facts = [(_str(f.get("name")).strip(), _str(f.get("value")).strip())
             for e in active for f in _items(e.details.get("facts"))]
    flags = [f"{a} {x['flag']}" for a, x in latest_labs(file).items()
             if x["flag"] in ("high", "low")]
    groups = {
        "cancer": [file.cancer],
        "stage": [stage] if stage else [],
        "variant": [f"{g} {c}" for g, c in variants if g and c],
        "gene": [g for g, _ in variants if g],
        "lab flag": flags,
        "treatment": [d for c in treatment.courses(file) for d in (c["drugs"] or [c["name"]])],
        "fact": [f"{n}: {v}" for n, v in facts if n and v and _norm(n) not in MANY],
    }
    return {k: {_norm(x): " ".join(x.split()) for x in reversed(v)} for k, v in groups.items()}


def similar(files, file: PatientFile, *, k=5) -> list[dict]:
    """The ``k`` other files that share the most with ``file`` (``features``): {file, title,
    cancer, kind, score, reasons [{feature, shared, weight, points}], text, weights, method}.
    The score is the sum of a feature's weight times the items shared (``WEIGHTS``,
    placeholders); a file that shares nothing is left out, and ties go by file id. Never the
    file itself, and a synthetic file only among synthetic files."""
    if not isinstance(k, int) or isinstance(k, bool) or k < 1:
        return []
    mine = features(file)
    out = []
    for other in files:
        if other.id == file.id or not _comparable(file, other):
            continue
        theirs = features(other)
        reasons = []
        for name, weight in WEIGHTS.items():
            shared = sorted(mine[name].keys() & theirs[name].keys())
            if shared:
                reasons.append({"feature": name, "shared": [mine[name][s] for s in shared],
                                "weight": weight, "points": weight * len(shared)})
        score = sum(r["points"] for r in reasons)
        if score:
            said = "; ".join(f"{r['feature']}: {', '.join(r['shared'])}" for r in reasons)
            out.append({"file": other.id, "title": other.title, "cancer": other.cancer,
                        "kind": other.kind, "score": score, "reasons": reasons,
                        "text": f"Shares {said}. Score {score}: {LOOKUP}, with placeholder "
                                "weights.",
                        "weights": PLACEHOLDER, "method": LOOKUP})
    out.sort(key=lambda r: (-r["score"], r["file"]))
    return out[:k]


# ---------------------------------------------------------------------------------- position

def position(files, file: PatientFile, analyte) -> dict:
    """Where ``file``'s latest value of ``analyte`` sits among the files of the same cancer (and
    the same side of synthetic) whose latest value is in the same unit. Always a dict with
    analyte, cancer and, when the file holds the analyte, unit, value, date, n (the files that
    compare, this one included) and other_units (files left out for another unit). With
    ``MIN_GROUP`` or more it adds rank (1 is the lowest; equal values share the lower rank),
    percentile (the share of the other files with a lower value, ties counted half), median and
    text; otherwise ``reason`` says why there is no position and there is no rank."""
    name = str(analyte)[:40]
    out: dict = {"analyte": name, "cancer": file.cancer}
    mine = latest_labs(file).get(analyte) if isinstance(analyte, str) else None
    if mine is None:
        return {**out, "reason": f"this file holds no {name} value"}
    group, other_units = {file.id: mine["value"]}, 0
    for f in files:
        if f.id == file.id or f.cancer != file.cancer or not _comparable(file, f):
            continue
        x = latest_labs(f).get(analyte)
        if x is None:
            continue
        if x["unit"] != mine["unit"]:
            other_units += 1
            continue
        group[f.id] = x["value"]
    n = len(group)
    unit = mine["unit"][:40] or "no unit"
    out.update(unit=mine["unit"], value=mine["value"], date=mine["date"], n=n,
               other_units=other_units)
    if n < MIN_GROUP:
        side = "synthetic " if file.kind == "synthetic" else ""
        return {**out, "reason": f"{count(n, side + 'file', side + 'files')} of {file.cancer[:40]} "
                                 f"cancer {'holds' if n == 1 else 'hold'} {name} in {unit}; a "
                                 f"position needs at least {MIN_GROUP}"}
    x = mine["value"]
    others = [v for i, v in group.items() if i != file.id]
    lower, same = sum(v < x for v in others), sum(v == x for v in others)
    pct = round(100 * (lower + 0.5 * same) / len(others), 1)
    return {**out, "rank": lower + 1, "percentile": pct,
            "median": statistics.median(group.values()),
            "text": f"{lower + 1} of {n} from the lowest; {pct:g} percent of the other files "
                    f"have a lower value. Among the files in this store: {LOOKUP}, not a "
                    "prognosis."}
