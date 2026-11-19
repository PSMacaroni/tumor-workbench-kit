"""Documents: reports and notes, the facts found in them with the sentence behind each, facts two
documents state differently, how a fact changed from one dated report to the next, the core
facts no report of the file states, and a search over every report.

A fact is observed: the document states it, in the sentence it keeps. Nothing is derived (a
percentage is never turned into a status, a pT into a stage) and nothing is settled by a vote:
two values are shown side by side for a person to check. Fact names are grouped without regard
to case or surrounding spaces; a finding shows the newest report's spelling, and its key keeps
the spelling of the first dated report that states the fact, so a later report spelt "grade"
does not change the key ``doc:Grade``. Adapted from MuFFLe++ ``workbench/documents.py``
(``conflicts`` with ``MANY``, ``missing_fields``, ``search``, ``history``, ``changes``,
``highlight``, ``agreement``).
"""

from __future__ import annotations

import re

from tumorkit.model import (
    IMPLEMENTED,
    INFERENCE,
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
CHANGE = ("a fact whose value in a dated document differs from the last earlier document that "
          "stated it")
MISSING = ("a core fact of the cancer's pathology report the rules found no statement of in the "
           "file's pathology reports (margins, nodes examined, pT and pN asked for only once a "
           "report states a resection)")
# facts that two documents may state differently without a conflict: each specimen has its own
# size, nodes and margins (positive at a lumpectomy, negative at the re-excision is the expected
# course), and performance status changes from visit to visit (MuFFLe++ documents.MANY, by fact
# name in lower case). They are shown in ``changes``, never as a conflict or an alert. Laterality
# is not here: two sides are a conflict unless a report states bilateral disease.
MANY = frozenset({"tumor size", "closest margin", "margins", "lymph nodes examined",
                  "lymph nodes positive", "specimen", "ecog performance status"})
BOTH_SIDES = "bilateral"
STOP = frozenset({"the", "a", "an", "of", "in", "on", "for", "and", "or", "is", "are", "was",
                  "with", "any", "to", "show", "find", "me", "what", "which", "where", "does",
                  "do", "say", "says"})
MAX_WORDS = 10  # words of a query searched for; the rest are ignored
CANNOT_SEE = [
    "Facts in tables, images or scanned pages without a text layer; reading errors of an OCR "
    "(only \"pNO\" is read as pN0).",
    "Negations and hedges beyond the rule set's words: a match in a clause that holds one is set "
    "aside, not read, and a negation more than 80 characters away is not seen.",
    "Which specimen a fact belongs to when a report covers several: every match is listed.",
    "A fact that falls across the cut of a sentence longer than 500 characters.",
    "A fact in a table or a list with no sentence around it (a value under its column header).",
    "A condition, a plan or a history worded without the words the rules look for (\"if\", "
    "\"plan\", \"history of\", \"prior\" ...), and a history section's later sentences: only "
    "the clause that names it is set aside.",
    "Which value an amended report means: when one report states two values of a fact, both "
    "are shown and neither is picked, also when a clause calls one of them the earlier "
    "result; a report that says addendum, amended, corrected, revised or in error adds \"the "
    "report says it was amended: read it\", and an earlier result it mentions is read like "
    "any other. A value a clause says was in error is read only beside another value of that "
    "fact, so a correction that does not name the fact again leaves it unread.",
    "A percent or a size given as a bound (\"less than 1%\", \"> 20%\", \">= 90%\", \"<1 "
    "cm\", \"at least 10%\"): it is not read as a value.",
    "A range (\"10-20%\", \"ECOG 1-2\"): no value is read from it.",
    "A receptor's sign that stands apart from its name or before a word (\"ER -\", \"PR: "
    "+\", \"ER + (95%)\", \"ER+ breast cancer\", \"ER/PR+\"): a sign is read only attached "
    "to the name and before the end, a separator, a bracket or the next receptor's name. A "
    "hyphen left hanging (\"ER- and PR-positive\") gives the last receptor only.",
    "A receptor named with a dash before a line break or a space and then a status word "
    "(\"ER-\" at a line's end with \"positive\" on the next line, \"ER- positive\"): a "
    "broken compound or a sign before the next fact's label, so nothing is read.",
    "A joined list of receptors whose values carry a bracket, a percent or a score, or are "
    "not as many as its names (\"ER/PR: positive (95%)/negative (0%)\", \"ER/PR/HER2: "
    "positive/negative\"): nothing is read from it, and no percent or score is ever read "
    "from a joined list.",
    "Anything said after the word control in its clause, and inside brackets that name a "
    "control.",
    "The side of the disease where the report gives only the side of a scan or a procedure, "
    "or names the breast without the disease, the word specimen, or a biopsy or operation "
    "after it (\"Left breast: invasive ductal carcinoma\"). A specimen's side is read as "
    "written, whatever the specimen shows.",
    "A rule match is not a pathologist's read: check the source sentence before relying on it.",
]


def _str(value) -> str:
    return value if isinstance(value, str) else ""


def _items(value) -> list:
    return [x for x in value if isinstance(x, dict)] if isinstance(value, (list, tuple)) else []


def _documents(file: PatientFile) -> list:
    return by_date(e for e in file.active if e.kind in KINDS)


def _title(file: PatientFile, entry_id: str) -> str:
    e = file.entry(entry_id)
    return _str(e.details.get("doc_type")) or e.name


def _whole(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _value(value) -> str:
    if isinstance(value, bool) or not isinstance(value, (str, int, float)):
        return ""
    return str(value).strip()


def facts(file: PatientFile) -> list[dict]:
    """Every fact in every document, in the documents' date order: ``{name, value, sentence,
    field, rule, start, end, entry_id, date, correction}`` (``start`` and ``end`` None when
    not stored; ``correction`` when the reader marked the fact as read from a report that says
    it was amended). A fact without a name or a value, as a hand-edited file may hold, is
    skipped."""
    out = []
    for e in _documents(file):
        text = _str(e.details.get("text"))
        rows = []
        for f in _items(e.details.get("facts")):
            name, value = _str(f.get("name")).strip(), _value(f.get("value"))
            if not name or not value:
                continue
            s, t = f.get("start"), f.get("end")
            ok = _whole(s) and _whole(t) and 0 <= s <= t <= len(text)
            rows.append({"name": name, "value": value, "sentence": _str(f.get("sentence")),
                         "field": _str(f.get("field")), "rule": _str(f.get("rule")),
                         "start": s if ok else None, "end": t if ok else None,
                         "entry_id": e.id, "date": e.date,
                         "correction": f.get("correction") is True})
        out += rows
    return out


def within(file: PatientFile) -> list[dict]:
    """A fact one report states with different values, one item per fact and report:
    ``{name, key, entry_id, date, amended, values: [{value, sentence, correction}]}``, ``values``
    being every statement of that fact in that report, in reading order. None of the values is
    the report's, whatever its clauses say: the reader never picks. ``amended`` when the report
    says it was amended (a clause says addendum, amended, corrected, revised or in error, so a
    fact of that report carries ``correction``), for a person to read."""
    out = []
    amended = {f["entry_id"] for f in facts(file) if f["correction"]}
    for rows in _groups(file).values():
        by_entry: dict[str, list[dict]] = {}
        for r in rows:
            by_entry.setdefault(r["entry_id"], []).append(r)
        for entry_id, own in by_entry.items():
            if len({_same(r["value"]) for r in own}) < 2:
                continue
            out.append({"name": own[-1]["name"], "key": _key(rows), "entry_id": entry_id,
                        "date": own[0]["date"], "amended": entry_id in amended,
                        "values": [{"value": r["value"], "sentence": r["sentence"],
                                    "correction": r["correction"]} for r in own]})
    return out


def _times(n: int) -> str:
    return {2: "twice", 3: "three times"}.get(n, f"{n} times")


def _same(value) -> str:
    return str(value).strip().lower()


def _groups(file: PatientFile) -> dict[str, list[dict]]:
    """Facts by name in lower case, each group in date order."""
    out: dict[str, list[dict]] = {}
    for f in facts(file):
        out.setdefault(f["name"].lower(), []).append(f)
    return out


def _newest(rows: list[dict]) -> dict:
    return next((r for r in reversed(rows) if r["date"]), rows[-1])


def _key(rows: list[dict]) -> str:
    """The spelling a finding's key keeps: the rule set's own name when any report spells it so
    (the rules always do, so a backdated "GRADE" keeps ``doc:Grade``), else the first dated
    statement's (a hand-written "grade" alone keeps ``doc:grade``)."""
    from tumorkit.intake import facts as rules

    canon = rules.CANONICAL.get(rows[0]["name"].lower())
    if canon and any(r["name"] == canon for r in rows):
        return canon
    return next((r for r in rows if r["date"]), rows[0])["name"]


def _stated(file: PatientFile, rows: list[dict]) -> str:
    return "; ".join(f"{r['value']} in the {_title(file, r['entry_id'])} of "
                     f"{show_date(file, r['date'])}" for r in rows)


def conflicts(file: PatientFile) -> list[dict]:
    """Facts stated with different values in two or more documents, every statement kept side
    by side (no vote): ``{name, key, values: [{value, entry_id, date, sentence}]}``. A fact in
    ``MANY`` is left out, and several values in one document alone are no conflict."""
    out = []
    for low, rows in _groups(file).items():
        if (low in MANY or len({_same(f["value"]) for f in rows}) < 2
                or len({f["entry_id"] for f in rows}) < 2
                or low == "laterality" and any(_same(f["value"]) == BOTH_SIDES for f in rows)):
            continue
        out.append({"name": _newest(rows)["name"], "key": _key(rows),
                    "values": [{"value": f["value"], "entry_id": f["entry_id"], "date": f["date"],
                                "sentence": f["sentence"]} for f in rows]})
    return out


def history(file: PatientFile) -> list[dict]:
    """The dated documents in date order with each fact each states: ``{entry_id, date, title,
    facts: {name in lower case: fact}}``. A fact a report states with two values (``within``)
    is left out of that report's row: the reader never picks. An undated document is not on the
    axis."""
    by_entry: dict[str, dict] = {}
    twice: set = set()
    for f in facts(file):
        own, low = by_entry.setdefault(f["entry_id"], {}), f["name"].lower()
        if low in own and _same(own[low]["value"]) != _same(f["value"]):
            twice.add((f["entry_id"], low))
        own.setdefault(low, f)
    return [{"entry_id": e.id, "date": e.date, "title": _title(file, e.id),
             "facts": {k: f for k, f in by_entry.get(e.id, {}).items() if (e.id, k) not in twice}}
            for e in _documents(file) if e.date]


def changes(file: PatientFile) -> list[dict]:
    """A fact whose value in a dated document differs from the last earlier document that stated
    it ("Grade 2 on 2024-03-06, 3 on 2024-04-15"): ``{field, from, to, from_entry, to_entry,
    from_date, to_date, key}``, ``field`` being the fact's name as the newest report spells it.
    Both sides are documented; neither is taken as the current one. A fact in ``MANY`` is shown
    here too (the size at biopsy, then at excision): a change, not a conflict."""
    names = {low: (_newest(rows)["name"], _key(rows)) for low, rows in _groups(file).items()}
    last: dict[str, tuple] = {}
    out = []
    for row in history(file):
        for low, f in row["facts"].items():
            prev = last.get(low)
            if prev and _same(prev[1]["value"]) != _same(f["value"]):
                out.append({"field": names[low][0], "from": prev[1]["value"], "to": f["value"],
                            "from_entry": prev[0]["entry_id"], "to_entry": row["entry_id"],
                            "from_date": prev[0]["date"], "to_date": row["date"],
                            "key": names[low][1]})
            last[low] = (row, f)
    return out


def _core(file: PatientFile) -> tuple[list[str], set, set]:
    """(the core facts asked for, the names stated, the names set aside) in the file's
    pathology reports. Only pathology entries with text are read; the facts only a resection
    states (``facts.RESECTION_ONLY``) are asked for only when a report states a resection
    specimen (``facts.RESECTION``), so a biopsy is not asked for its margins."""
    from tumorkit.intake import facts as rules

    cancer = str(file.cancer or "").strip().lower()
    core = rules.CORE.get(cancer, ())
    reports = [e for e in _documents(file)
               if e.kind == "pathology" and _str(e.details.get("text")).strip()]
    if not core or not reports:
        return [], set(), set()
    ids = {e.id for e in reports}
    own = [f for f in facts(file) if f["entry_id"] in ids]
    resection = any(f["name"].lower() == "specimen" and rules.RESECTION.search(f["value"])
                    for f in own)
    only = {n.lower() for n in rules.RESECTION_ONLY.get(cancer, ())}
    asked = [n for n in core if resection or n.lower() not in only]
    aside = {_str(a.get("name")).strip().lower()
             for e in reports for a in _items(e.details.get("set_aside"))}
    return asked, {f["name"].lower() for f in own}, aside


def missing(file: PatientFile) -> list[str]:
    """The core facts of the file's cancer (``facts.CORE``) the rules found no statement of in
    the file's pathology reports (``_core``); a fact only set aside is not missing (``unclear``).
    ``[]`` for a cancer without a core list or a file without a pathology report."""
    asked, stated, aside = _core(file)
    return [n for n in asked if n.lower() not in stated and n.lower() not in aside]


def unclear(file: PatientFile) -> list[str]:
    """The core facts the pathology reports state only with a negation, a hedge or in another
    context (their matches are in ``set_aside``)."""
    asked, stated, aside = _core(file)
    return [n for n in asked if n.lower() not in stated and n.lower() in aside]


def _word(w: str) -> re.Pattern:
    """Short words match whole words only ("er" must not match "her"); longer ones also match
    as a prefix ("node" finds "nodes")."""
    return re.compile(rf"\b{re.escape(w)}\b" if len(w) <= 3 else rf"\b{re.escape(w)}", re.I)


def search(file: PatientFile, query) -> list[dict]:
    """The sentences of the file's documents that hold every word of ``query`` (or a synonym:
    "estrogen" finds "ER"), case-insensitive: ``{entry_id, date, title, start, end, sentence,
    spans}``, ``spans`` the (start, end) in the text of each word found. Empty for an empty
    query; at most ``MAX_WORDS`` words are searched."""
    from tumorkit.intake import facts as rules

    words = [w for w in re.findall(r"[\w+%./-]+", _str(query).lower()) if w not in STOP]
    if not words:
        return []
    syn = {**rules.SYNONYMS.get("general", {}),
           **rules.SYNONYMS.get(str(file.cancer or "").strip().lower(), {})}
    alts = [[_word(w), *(_word(s) for s in syn.get(w, []))] for w in words[:MAX_WORDS]]
    hits = []
    for e in _documents(file):
        text = _str(e.details.get("text"))
        for s, t in rules.spans(text):
            found = [[m.span() for p in group for m in p.finditer(text, s, t)] for group in alts]
            if all(found):
                hits.append({"entry_id": e.id, "date": e.date, "title": _title(file, e.id),
                             "start": s, "end": t, "sentence": " ".join(text[s:t].split()),
                             "spans": sorted(x for g in found for x in g)})
    return hits


def highlight(text: str, spans) -> list[tuple[str, bool]]:
    """``text`` cut into (piece, highlighted) runs, overlapping spans merged; a span that is not
    two whole numbers inside the text is left out."""
    text = _str(text)
    good = sorted((a, b) for a, b in (s for s in spans or () if isinstance(s, (list, tuple))
                                      and len(s) == 2)
                  if _whole(a) and _whole(b) and 0 <= a < b <= len(text))
    merged: list[list[int]] = []
    for a, b in good:
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    out, pos = [], 0
    for a, b in merged:
        if a > pos:
            out.append((text[pos:a], False))
        out.append((text[a:b], True))
        pos = b
    if pos < len(text):
        out.append((text[pos:], False))
    return out


def agreement(entry, reader=None) -> list[dict]:
    """The document's facts beside a reader's (a model's) for one entry, by fact name:
    ``{name, documented, model, kind}`` with ``kind`` "agree", "disagree", "documented only" or
    "model-read only"; the documented side is observed, the model-read side a model inference.
    ``reader(text) -> [{name, value}]`` is injected; none is shipped. No reader or no text:
    ``[]``. A reader that fails gives one row of kind "refused" with the reason."""
    if reader is None:
        return []
    text = _str(entry.details.get("text"))
    if not text.strip():
        return []
    try:
        read = reader(text)
    except Exception as err:  # someone else's reader: its failure is a refusal, not a crash
        return [{"name": "", "documented": None, "model": None, "kind": "refused",
                 "why": f"the reader failed ({str(err)[:40]})"}]
    sides: dict[str, dict] = {}
    for side, items in (("documented", entry.details.get("facts")), ("model", read)):
        for f in _items(items):
            name, value = _str(f.get("name")).strip(), _value(f.get("value"))
            if name and value:
                row = sides.setdefault(name.lower(), {"name": name, "documented": None,
                                                      "model": None})
                row[side] = row[side] or value
    out = []
    for row in sides.values():
        d, m = row["documented"], row["model"]
        kind = ("model-read only" if d is None else "documented only" if m is None
                else "agree" if _same(d) == _same(m) else "disagree")
        out.append({**row, "kind": kind, "documented_label": OBSERVED, "model_label": INFERENCE})
    return out


def findings(file: PatientFile) -> list[Finding]:
    out = []
    twice = {(w["entry_id"], w["name"].lower()): w for w in within(file)}
    for rows in _groups(file).values():
        f = _newest(rows)
        w = twice.get((f["entry_id"], f["name"].lower()))
        if w:  # one report, two values or more: none is picked
            values = list(dict.fromkeys(v["value"] for v in w["values"]))
            text = (f"{f['name']}: stated as {' and as '.join(values)} in the "
                    f"{_title(file, f['entry_id'])} of {show_date(file, f['date'])}; "
                    f"{'neither' if len(values) == 2 else 'none'} is picked.")
            value = " or ".join(values)
        else:
            quote = f' "{f["sentence"]}"' if f["sentence"] else ""
            text = (f"{f['name']}: {f['value']}, stated in the {_title(file, f['entry_id'])} of "
                    f"{show_date(file, f['date'])}.{quote}"
                    + (" The report says it was amended: read it." if f["correction"] else ""))
            value = f["value"]
        out.append(Finding(f"doc:{_key(rows)}", text, OBSERVED, "documents", (f["entry_id"],),
                           {"value": value}))
    for w in within(file):
        sides = ", ".join(f"{v['value']} (\"{v['sentence']}\")" for v in w["values"])
        text = (f"{w['name']}: stated {_times(len(w['values']))} with different values in this "
                f"report (the {_title(file, w['entry_id'])} of {show_date(file, w['date'])}): "
                f"{sides}; {'neither' if len(w['values']) == 2 else 'none'} is picked."
                + (" The report says it was amended: read it." if w["amended"] else ""))
        out.append(Finding(f"doc:{w['key']}:within:{w['entry_id']}", text, OBSERVED,
                           "documents", (w["entry_id"],)))
    for c in conflicts(file):
        out.append(Finding(
            f"doc:{c['key']}:conflict",
            f"The documents disagree on {c['name']}: {_stated(file, c['values'])}.",
            OBSERVED, "documents", tuple(dict.fromkeys(v["entry_id"] for v in c["values"]))))
    seen = set()
    for ch in changes(file):
        key = f"doc:{ch['key']}:change:{ch['to_date']}"
        if key in seen:  # two reports of one day: the first change of that day is shown
            continue
        seen.add(key)
        out.append(Finding(
            key, f"{ch['field']} changed from {ch['from']} in the "
            f"{_title(file, ch['from_entry'])} of {show_date(file, ch['from_date'])} to "
            f"{ch['to']} in the {_title(file, ch['to_entry'])} of "
            f"{show_date(file, ch['to_date'])}.",
            OBSERVED, "documents", (ch["from_entry"], ch["to_entry"]),
            {"from": ch["from"], "to": ch["to"]}))
    for name in missing(file):
        out.append(Finding(
            f"doc:missing:{name}", f"The rules found no statement of {name} in this file's "
            f"pathology reports ({name} is on the core list for a {file.cancer} pathology "
            "report, MuFFLe++'s).", OBSERVED, "documents"))
    for name in unclear(file):
        out.append(Finding(
            f"doc:set aside:{name}", f"{name} is stated in this file's pathology reports only "
            "with a negation, a hedge or in another context: see set aside.", OBSERVED,
            "documents"))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    from tumorkit.intake import facts as rules

    quiet = {n.lower() for n in rules.NO_ALERT.get(str(file.cancer or "").strip().lower(), ())}
    out = []
    for c in conflicts(file):
        if c["name"].lower() in quiet:  # the grade's alert carries the discordance
            continue
        last = _newest(c["values"])
        out.append(Alert(
            f"The documents disagree on {c['name']}: {_stated(file, c['values'])}",
            OBSERVED, CONFLICT, None, last["date"], "strong",
            "Each value is quoted from its document; which one holds needs a person to check.",
            1, ("documents", last["entry_id"]), f"doc:{c['key']}:conflict"))
    return out


def summary(file: PatientFile) -> dict:
    docs = _documents(file)
    if not docs:
        return {"headline": "No documents", "lines": [], "count": 0}
    waiting = [e for e in docs if e.status == QUEUED]
    gaps = missing(file)
    lines = [f.text for f in findings(file)] + [
        f"The {_str(e.details.get('doc_type')) or e.name} of {show_date(file, e.date)} is waiting "
        f"for a reader: {_str(e.details.get('queued_reason')) or 'no text found'}."
        for e in waiting]
    return {"headline": f"{count(len(docs), 'document', 'documents')}, "
                        f"{count(len(facts(file)), 'fact', 'facts')}, "
                        f"{len(conflicts(file))} stated differently"
                        + (f", {count(len(gaps), 'core fact', 'core facts')} not found by the "
                           "rules" if gaps else ""),
            "lines": lines, "count": len(docs)}


def methods() -> list[dict]:
    from tumorkit.intake import facts as rules

    return [
        {"rule": f"report facts read by named patterns ({rules.RULES_VERSION}); a match in a "
                 "negated or hedged clause is set aside", "source": None,
         "status": IMPLEMENTED, "applies_to": "general rules for every cancer; "
                                             + ", ".join(k for k in rules.RULES if k != "general")
                                             + " rules for that cancer (from MuFFLe++)"},
        {"rule": CONFLICT, "source": None, "status": IMPLEMENTED,
         "applies_to": "every cancer; not " + ", ".join(sorted(MANY))},
        {"rule": CHANGE, "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": MISSING, "source": None, "status": IMPLEMENTED,
         "applies_to": ", ".join(rules.CORE) + " (core list from MuFFLe++)"},
    ]


WORKBENCH = register(Workbench(
    key="documents", title="Documents", kinds=KINDS, status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.documents:render"))
