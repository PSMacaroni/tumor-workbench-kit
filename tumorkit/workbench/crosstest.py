"""Across tests: where two sources in a patient's record disagree, and what the record lacks or
holds only in an old value. Each disagreement names both sides; it never says which one is right
and never suggests a test or a treatment. The rules are data (``RULES``, ``GAP_RULES``); the
staleness cutoffs are placeholders and say so.

It reads the entries itself, with every ``details`` value type-checked, because a file can be
edited by hand. The labs and imaging workbenches are imported inside the functions that use them.
It never calls ``timeline.all_findings``, ``timeline.all_alerts`` or ``workbench.load_all``: it is
registered among the workbenches, so that would recurse.

Ideas adapted from MuFFLe++ ``src/muffle/crosstest.py`` (``discrepancies``,
``uncertainty_reducers``); docs/crosstest.md says what was kept and what was left out.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import date, datetime

from tumorkit.model import (
    DAYS_PER_MONTH,
    IMPLEMENTED,
    OBSERVED,
    PLACEHOLDER,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    show_date,
)
from tumorkit.workbench import Workbench, register

TESTS = ("lab", "sequencing", "pathology", "imaging", "document")  # never "evidence"
DOCS = ("document", "pathology")
OPENS = {"lab": "labs", "sequencing": "sequencing", "document": "documents",
         "pathology": "documents", "imaging": "imaging"}
PROFILE_FIELDS = ("diagnosis", "stage")
# stage 0 only after the word "stage" (or as the whole value), so "(0/3 nodes)" is not a stage
_STAGE = re.compile(r"\bstage\s(0)\b|\b(IV|I{1,3})([ABC])?\b", re.I)


@dataclass(frozen=True)
class Rule:
    """One comparison across a file's tests, or one check of what the record lacks. ``name`` goes
    into the keys (``crosstest:<name>:...``). ``cancers`` is None for every cancer. A rule that
    raises an alert gives the alert's trust and why."""
    name: str
    compares: str
    cancers: tuple | None = None
    source: Source | None = None
    alerts: bool = False
    trust: str = "moderate"
    why: str = ""


BEFORE = 90  # days; a placeholder (BEFORE_SOURCE)
BEFORE_SOURCE = Source(PLACEHOLDER, "90 days: a placeholder, not from a guideline; the biopsy, "
                                    "staging scans and baseline labs of the work-up are often "
                                    "dated days or weeks before the diagnosis is recorded")

# doc-vs-doc raises no alert: the documents workbench raises one for the same disagreement
RULES = [
    Rule("doc-vs-doc", "the same fact stated with different values by two documents (the fact's "
                       "name compared in any case; not a fact that may differ by specimen, such "
                       "as the tumor size at biopsy and at excision)"),
    Rule("doc-vs-profile", "a fact in the newest document that states it, against the profile's "
                           "stage, diagnosis or a biomarker (a biomarker's value must match "
                           "word for word, so a difference in wording counts)", alerts=True,
         why="The document's value is read by text rules; the profile holds what was entered or "
             "imported. A later specimen, a restaging or an error on one side all look the same."),
    Rule("marker-vs-imaging", "a raised marker rise alert while the newest stated imaging read is "
                              "response or stable; or imaging read as progression while every "
                              "marker with a rise rule is flat or falling (only where the labs "
                              "workbench has a rise rule with a source for the file's cancer)",
         alerts=True, why="One rise in one specimen, and a read taken from the report's sentences "
                          "by text rules; a marker can move before imaging shows a change."),
    Rule("variant-gone", "a variant reported in an earlier sequencing result and absent from the "
                         "newest one", alerts=True,
         why="A variant can fall below what an assay detects, and two samples can differ (tissue "
             "or blood, another assay or panel)."),
    Rule("treatment-open", "a treatment recorded with no end date while a later treatment has "
                           "started (of a higher line when both state their line)"),
    Rule("before-diagnosis", f"a test result dated more than {BEFORE} days before the earliest "
                             "diagnosis event (an event of type diagnosis, named as one, or "
                             "named as the profile's diagnosis)", source=BEFORE_SOURCE),
]
BY_NAME = {r.name: r for r in RULES}

STALE = {"imaging": 12, "lab": 6}  # months; placeholders (STALE_SOURCE)
STALE_SOURCE = Source(PLACEHOLDER, "12 months for imaging and 6 for labs: placeholders, not from a "
                                   "guideline; how often a test is repeated depends on the cancer, "
                                   "its stage and the treatment")
GAP_RULES = [
    Rule("none-recorded", "no lab result, sequencing result, imaging or report is recorded"),
    Rule("stale", "the newest imaging or lab result is older than a cutoff, counted to the "
                  "version's date (in a relative file, to the newest entry)", source=STALE_SOURCE),
    Rule("one-value", "a marker with a rise rule for the file's cancer has fewer than two dated "
                      "values, so no trend can be read"),
    Rule("profile-missing", "the profile has no diagnosis or no stage"),
]


def _applies(rule: Rule, file: PatientFile) -> bool:
    return rule.cancers is None or file.cancer in rule.cancers


def _norm(value) -> str:
    return " ".join(str(value).split()).lower()


def _text(value) -> str | None:
    """A text value, or a number written as text (a hand-edited file); None for anything else."""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return f"{value:g}"
    return value.strip() if isinstance(value, str) and value.strip() else None


def _dated(file: PatientFile, kinds) -> list:
    """The active dated entries of these kinds, oldest first."""
    return by_date(e for e in file.active if e.kind in kinds and e.date)


def _label(file: PatientFile, e) -> str:
    """"Lumpectomy, left breast (pathology report, 2024-04-15)"."""
    kind = _text(e.details.get("doc_type")) or e.kind
    return f"{e.name} ({kind}, {show_date(file, e.date)})"


def _side(file: PatientFile, e, says: str, sentence: str = "") -> dict:
    return {"entry_id": e.id, "date": e.date, "source": _label(file, e), "says": says,
            "sentence": sentence}


def _item(rule: str, part: str, text: str, sides: list, threshold: Source | None = None) -> dict:
    return {"rule": rule, "key": f"crosstest:{rule}:{part}", "text": text, "sides": sides,
            "threshold": threshold}


# --------------------------------------------------------------------------- the comparisons

def _facts(file: PatientFile) -> dict[str, list[dict]]:
    """Each fact name's statements in the dated documents, oldest document first. A fact whose
    name is not text, or whose value is neither text nor a number, is skipped."""
    out: dict[str, list[dict]] = {}
    for e in _dated(file, DOCS):
        facts = e.details.get("facts")
        for f in facts if isinstance(facts, (list, tuple)) else []:
            if not isinstance(f, dict):
                continue
            name, value, sentence = f.get("name"), _text(f.get("value")), f.get("sentence")
            name = name.strip() if isinstance(name, str) else ""
            if name and value:
                out.setdefault(name.lower(), []).append({
                    "name": name, "value": value, "entry": e,
                    "sentence": sentence if isinstance(sentence, str) else ""})
    return out


def _doc_vs_doc(file: PatientFile) -> list[dict]:
    from tumorkit.workbench.documents import MANY  # facts that may differ by specimen

    out = []
    for key, rows in _facts(file).items():
        if key in MANY:  # a biopsy and an excision may state two tumor sizes: no disagreement
            continue
        new = rows[-1]
        name = new["name"]
        old = next((r for r in reversed(rows) if r["entry"].id != new["entry"].id
                    and _norm(r["value"]) != _norm(new["value"])), None)
        if old is None:
            continue
        sides = [_side(file, r["entry"], r["value"], r["sentence"]) for r in (new, old)]
        out.append(_item("doc-vs-doc", key,
                         f"Two documents state {name} differently: {new['value']} in "
                         f"{sides[0]['source']}, {old['value']} in {sides[1]['source']}.", sides))
    return out


def _stage(text: str) -> tuple | None:
    """("II", "B") from "Stage IIB" or "IIB (pT2 pN1a M0)", ("0", "") from "Stage 0" or "0";
    None when no stage group is named."""
    if text.strip() == "0":
        return ("0", "")
    m = _STAGE.search(text)
    if m is None:
        return None
    return ("0", "") if m.group(1) else (m.group(2).upper(), (m.group(3) or "").upper())


def _same_stage(a: str, b: str) -> bool:
    """True unless both name a stage group and the groups (or both letters) differ."""
    x, y = _stage(a), _stage(b)
    if x is None or y is None:
        return True  # nothing to compare
    return x[0] == y[0] and (not x[1] or not y[1] or x[1] == y[1])


def _profile_fields(file: PatientFile) -> dict[str, tuple]:
    """Lower-case name -> (name, value, version that set it): stage, diagnosis, each biomarker."""
    set_in: dict[str, int] = {}
    for v in file.versions:
        for key in v.profile:
            set_in[key] = v.n
    profile, out = file.profile, {}
    for key in PROFILE_FIELDS:
        value = _text(profile.get(key))
        if value:
            out[key] = (key, value, set_in.get(key))
    markers = profile.get("biomarkers")
    for name, value in (markers.items() if isinstance(markers, dict) else ()):
        name, value = _text(name), _text(value)
        if name and value:
            out.setdefault(name.lower(), (name, value, set_in.get("biomarkers")))
    return out


def _doc_vs_profile(file: PatientFile) -> list[dict]:
    fields, out = _profile_fields(file), []
    for key, rows in _facts(file).items():
        held = fields.get(key)
        if held is None:
            continue
        field, value, version = held
        new = rows[-1]
        name = new["name"]
        x, y = _norm(new["value"]), _norm(value)
        if field == "stage":
            same = _same_stage(x, y)
        elif field == "diagnosis":  # free text: one naming the other in more words agrees
            same = x in y or y in x
        else:
            same = x == y
        if same:
            continue
        doc = _side(file, new["entry"], new["value"], new["sentence"])
        profile = {"entry_id": None, "date": None, "says": value, "sentence": "",
                   "source": f"the profile (set in version {version})"}
        out.append(_item("doc-vs-profile", field.lower(),
                         f"{doc['source']} states {name} {new['value']}; {profile['source']} "
                         f"holds {field} {value}.", [doc, profile]))
    return out


def _status(e) -> str | None:
    read = e.details.get("read")
    status = read.get("status") if isinstance(read, dict) else None
    return status if isinstance(status, str) else None


def _marker_vs_imaging(file: PatientFile) -> list[dict]:
    from tumorkit.workbench import imaging, labs

    rules = labs.rise_rules_for(file.cancer)
    reads = [e for e in _dated(file, ("imaging",)) if _status(e) in imaging.READ]
    if not (rules and reads):
        return []
    scan = reads[-1]
    status = _status(scan)
    read = _side(file, scan, f"the report states {imaging.READ[status]}")
    out = []
    if status in ("response", "stable"):
        for a in labs.alerts(file):
            parts = a.key.split(":")  # labs:<analyte>:rise:<rule name>
            rise = parts[0] == "labs" and parts[2:3] == ["rise"]
            lab = file.entry(a.opens[1]) if rise else None
            if lab is not None:
                analyte = _text(lab.details.get("analyte")) or lab.name
                out.append(_item("marker-vs-imaging", analyte,
                                 f"{a.what}, while the newest imaging with a stated read, "
                                 f"{read['source']}, states {imaging.READ[status]}.",
                                 [_side(file, lab, a.what), read], a.threshold))
    elif status == "progression":
        # a marker counts when its newer value is dated on or after the previous stated read
        since = reads[-2].date if len(reads) > 1 else ""
        series, moves = labs.series(file), []
        for analyte in dict.fromkeys(x for r in rules for x in r.analytes):
            dated = [p for p in series.get(analyte, []) if p["date"]]
            if (len(dated) >= 2 and dated[-2]["unit"] == dated[-1]["unit"]
                    and dated[-1]["date"] >= since):
                moves.append((analyte, dated[-2], dated[-1]))
        if moves and all(after["value"] <= before["value"] for _, before, after in moves):
            said = "; ".join(f"{x} {b['value']:g} to {a['value']:g} {a['unit']} "
                             f"({show_date(file, b['date'])} to {show_date(file, a['date'])})"
                             for x, b, a in moves)
            newest = max((a for _, _, a in moves), key=lambda p: p["date"])
            lab = _side(file, file.entry(newest["entry_id"]), said)
            out.append(_item("marker-vs-imaging", "progression",
                             f"{read['source']} states progression, while every marker with a "
                             f"rise rule is flat or falling: {said}.", [read, lab]))
    return out


def _variants(e) -> dict:
    """(gene, change) -> variant, for a sequencing entry's well-formed variants."""
    rows = e.details.get("variants")
    return {(v["gene"], v["change"]): v for v in (rows if isinstance(rows, (list, tuple)) else [])
            if isinstance(v, dict) and isinstance(v.get("gene"), str)
            and isinstance(v.get("change"), str)}


def _sample(e) -> str:
    return _text(e.details.get("sample")) or e.name


def _variant_gone(file: PatientFile) -> list[dict]:
    samples = _dated(file, ("sequencing",))
    if len(samples) < 2:
        return []
    newest = samples[-1]
    held, last_seen = _variants(newest), {}
    for s in samples:
        if s.date < newest.date:
            last_seen.update(dict.fromkeys(_variants(s), s))
    out = []
    for (gene, change), s in last_seen.items():
        if (gene, change) in held:
            continue
        a, b = _text(s.details.get("assay")), _text(newest.details.get("assay"))
        if not (a and b):
            note = "the assay is not recorded for both, so whether they match is not known"
        elif _norm(a) != _norm(b):
            note = f"the assays differ ({a}; {b}), which can explain it"
        else:
            note = f"both by the same assay ({a})"
        panel = newest.details.get("panel")
        if isinstance(panel, (list, tuple)) and gene not in panel:
            note += f"; the later sample's panel does not list {gene}"
        out.append(_item(
            "variant-gone", f"{gene}:{change}",
            f"{gene} {change} was reported in sample {_sample(s)} ({show_date(file, s.date)}) "
            f"and is absent from the later sample {_sample(newest)} "
            f"({show_date(file, newest.date)}); {note}.",
            [_side(file, newest, f"{gene} {change} not reported"),
             _side(file, s, f"{gene} {change} reported")]))
    return out


def _line(e) -> int | None:
    line = e.details.get("line")
    return line if isinstance(line, int) and not isinstance(line, bool) else None


def _treatment_open(file: PatientFile) -> list[dict]:
    """When both entries state their line, only a later entry of a higher line counts; when
    either does not, any later start counts and the sentence says they may be given together."""
    rx, out = _dated(file, ("treatment",)), []
    for t in rx:
        later = next((u for u in rx if u.date > t.date and (
            _line(t) is None or _line(u) is None or _line(u) > _line(t))), None)
        if t.end_date or later is None:
            continue
        both = _line(t) is not None and _line(later) is not None
        tail = (f"; line {_line(later)} after line {_line(t)}" if both else
                "; the record does not state both lines, so the two may be given together")
        out.append(_item(
            "treatment-open", f"{t.name}:{t.date}",
            f"{t.name} (from {show_date(file, t.date)}) is recorded with no end date, and "
            f"{later.name} started later, on {show_date(file, later.date)}{tail}.",
            [_side(file, later, f"started {show_date(file, later.date)}"),
             _side(file, t, "no end date recorded")]))
    return out


def _is_diagnosis(e, diagnosis: str) -> bool:
    """An event of type diagnosis, one whose name says so, or one named as the profile's
    diagnosis (a FHIR Condition of the cancer; a comorbidity's Condition is none of these)."""
    return (e.details.get("type") == "diagnosis" or "diagnos" in e.name.lower()
            or (bool(diagnosis) and _norm(e.name) == diagnosis))


def _before_diagnosis(file: PatientFile) -> list[dict]:
    diagnosis = _norm(_text(file.profile.get("diagnosis")) or "")
    first = next((e for e in _dated(file, ("event",)) if _is_diagnosis(e, diagnosis)), None)
    if first is None:
        return []
    dx = _side(file, first, f"diagnosis event of {show_date(file, first.date)}")
    out, day = [], date.fromisoformat(first.date)
    for e in _dated(file, TESTS):
        days = (day - date.fromisoformat(e.date)).days
        if days > BEFORE:
            out.append(_item(
                "before-diagnosis", e.id,
                f"{_label(file, e)} is dated {days} days before the earliest diagnosis event, "
                f"{first.name} of {show_date(file, first.date)}; more than {BEFORE} days is a "
                "placeholder cutoff, not from a guideline.",
                [dx, _side(file, e, f"dated {show_date(file, e.date)}")], BEFORE_SOURCE))
    return out


_CHECKS = {"doc-vs-doc": _doc_vs_doc, "doc-vs-profile": _doc_vs_profile,
           "marker-vs-imaging": _marker_vs_imaging, "variant-gone": _variant_gone,
           "treatment-open": _treatment_open, "before-diagnosis": _before_diagnosis}


def discrepancies(file: PatientFile) -> list[dict]:
    """Where two sources in the record disagree, rule by rule: ``rule``, ``key``, a plain
    ``text``, the two ``sides`` (each ``entry_id``, ``date``, ``source``, ``says``, ``sentence``;
    the newer first where the rule has an order) and the ``threshold`` it rests on, if any. Keys
    are unique: of two items with one key (two rise rules on one marker, say) the first is kept."""
    out: dict[str, dict] = {}
    for r in RULES:
        for d in _CHECKS[r.name](file) if _applies(r, file) else []:
            out.setdefault(d["key"], d)
    return list(out.values())


# ------------------------------------------------------------------------------------ the gaps

def _as_of(file: PatientFile) -> tuple[date, str] | None:
    """The date staleness is counted to: the version's date, or in a relative file (whose dates
    count from a made-up anchor, or when the version's date cannot be read) the newest dated
    entry."""
    if file.dates != "relative":
        try:
            day = datetime.fromisoformat(file.latest.created).date()
            return day, f"version {file.latest.n} of {day.isoformat()}"
        except (TypeError, ValueError):
            pass  # a hand-edited timestamp: count to the newest entry instead
    dated = _dated(file, TESTS + ("treatment", "procedure", "event", "record"))
    if not dated:
        return None
    day = dated[-1].date
    return date.fromisoformat(day), f"the newest entry, {show_date(file, day)}"


def _gap(rule: str, part: str, text: str, entry_ids=(), value=None) -> dict:
    return {"rule": rule, "key": f"crosstest:{rule}:{part}", "text": text,
            "entry_ids": tuple(entry_ids), "value": value}


def gaps(file: PatientFile) -> list[dict]:
    """What the record lacks or holds only in an old value, as facts about the record:
    ``rule``, ``key``, ``text``, ``entry_ids`` and ``value`` (months, for a stale test)."""
    from tumorkit.workbench import labs

    tests = [e for e in file.active if e.kind in TESTS]
    out = [_gap("none-recorded", kinds[0], f"No {what} is recorded.")
           for kinds, what in ((("lab",), "lab result"), (("sequencing",), "sequencing result"),
                               (("imaging",), "imaging"), (DOCS, "report or note"))
           if not any(e.kind in kinds for e in tests)]
    as_of = _as_of(file)
    for kind, limit in STALE.items():
        rows = _dated(file, (kind,))
        if not (rows and as_of):
            continue
        days = (as_of[0] - date.fromisoformat(rows[-1].date)).days
        if days > limit * DAYS_PER_MONTH:
            months = int(days // DAYS_PER_MONTH)
            what = "imaging" if kind == "imaging" else "lab result"
            out.append(_gap(
                "stale", kind,
                f"The newest {what} is {months} months old ({show_date(file, rows[-1].date)}, "
                f"counted to {as_of[1]}); more than {limit} months is a placeholder cutoff, not "
                "from a guideline.", [rows[-1].id], months))
    series = labs.series(file)
    for analyte in dict.fromkeys(x for r in labs.rise_rules_for(file.cancer) for x in r.analytes):
        points = series.get(analyte, [])
        dated = [p for p in points if p["date"]]
        if points and len(dated) < 2:
            out.append(_gap("one-value", analyte,
                            f"{analyte} has {count(len(dated), 'dated value', 'dated values')}; "
                            "a trend needs two.", [p["entry_id"] for p in points]))
    profile = file.profile
    out += [_gap("profile-missing", key, f"The profile has no {key}.")
            for key in PROFILE_FIELDS if not _text(profile.get(key))]
    return out


# ---------------------------------------------------------------------------- the workbench

def findings(file: PatientFile) -> list[Finding]:
    """One finding per discrepancy (observed: both sides are in the record) and per gap."""
    out = [Finding(d["key"], d["text"], OBSERVED, "crosstest",
                   tuple(s["entry_id"] for s in d["sides"] if s["entry_id"]))
           for d in discrepancies(file)]
    return out + [Finding(g["key"], g["text"], OBSERVED, "crosstest", g["entry_ids"],
                          {} if g["value"] is None else {"value": g["value"], "unit": "months"})
                  for g in gaps(file)]


def _opens(file: PatientFile, d: dict) -> tuple[tuple, str | None]:
    """((workbench, entry id), date) of the newer side that is an entry."""
    sides = [s for s in d["sides"] if s["entry_id"]]
    newest = max(sides, key=lambda s: s["date"] or "")  # max keeps the first of equal dates
    e = file.entry(newest["entry_id"])
    return (e.workbench or OPENS.get(e.kind, ""), e.id), newest["date"]


def alerts(file: PatientFile) -> list[Alert]:
    out = []
    for d in discrepancies(file):
        rule = BY_NAME[d["rule"]]
        if not rule.alerts:
            continue
        opens, when = _opens(file, d)
        out.append(Alert(d["text"].rstrip("."), OBSERVED, rule.compares, d["threshold"], when,
                         rule.trust, rule.why, 2, opens, d["key"]))
    return out


def summary(file: PatientFile) -> dict:
    found, missing = discrepancies(file), gaps(file)
    return {"headline": f"{count(len(found), 'disagreement', 'disagreements')} between sources, "
                        f"{count(len(missing), 'gap', 'gaps')} in the record",
            "lines": [x["text"] for x in found + missing], "count": len(found) + len(missing)}


def methods() -> list[dict]:
    from tumorkit.workbench import labs

    def row(rule: Rule, text: str, source, applies: str) -> dict:
        return {"rule": f"{rule.name}: {text}", "source": source, "status": IMPLEMENTED,
                "applies_to": applies}

    every = "every cancer"
    out = []
    for r in RULES + GAP_RULES:
        applies = f"{', '.join(r.cancers)} cancer" if r.cancers else every
        if r.name != "marker-vs-imaging":
            out.append(row(r, r.compares, r.source, applies))
            continue
        # only rise rules: another kind of rule added to labs.RULES later is not read here
        rises = [x for x in labs.RULES if isinstance(x, labs.RiseRule)]
        out += [row(r, f"{r.compares}; the rise is the labs rule {x.name}", x.source,
                    f"{', '.join(x.analytes)} in {', '.join(x.cancers)} cancer")
                for x in rises] or [row(r, r.compares, None, "no cancer yet: no rise rule with a "
                                                             "source is shipped")]
    return out


WORKBENCH = register(Workbench(
    key="crosstest", title="Across tests", kinds=(), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.crosstest:render"))
