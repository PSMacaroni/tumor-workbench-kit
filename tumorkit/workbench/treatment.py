"""Treatment: the lines of therapy in a file, how long each ran, what ended it, and the data for a
swimmer lane of one patient's course. It describes what the record holds; it never says what to
give next.

A line the record states (``details.line``) is kept as stated: observed. A course whose line the
record does not state is placed by a ``LineRule``: model inference. Drugs started within the
rule's window after a line starts belong to that line; a drug outside the line started later, or
a gap without treatment longer than the rule's gap, starts a new line. The published rules come
from one cancer each and their gaps differ, so a rule applies only to the cancers its paper
covers and every other cancer gets one default rule whose numbers are placeholders.

A course without an end date has no stop date recorded. That is not an observation that it goes
on: it is measured to the file's last dated entry and every text says the stop is not recorded.
"""

from __future__ import annotations

import re
import string
from dataclasses import dataclass
from datetime import date

from tumorkit import workbench
from tumorkit.model import (
    EVENT_TYPES,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    STOP_REASONS,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    day_of,
    is_date,
    show_date,
)
from tumorkit.workbench import Workbench, register

STATED = "stated in the record"
NO_STOP = "no stop date recorded"
DRUGS_STATED, DRUGS_RECOGNISED, DRUGS_PARTLY, DRUGS_SPLIT, DRUGS_NONE = (
    "stated", "recognised in the name", "partly recognised in the name", "split from the name",
    "no drug name read")
SCHEDULE = "a schedule or cycle word, not a drug"
COURSE = "a word for a kind of course that names no drug"
# words a course name may hold that are not drug names, each with the reason; a word is dropped
# from a part of the name before the part is read as a drug name
HYALURONIDASE = ("an enzyme co-formulated for subcutaneous delivery "
                 "(trastuzumab/hyaluronidase), not an anticancer drug")
NOT_DRUG_WORDS = {
    **dict.fromkeys(("weekly", "daily", "every", "biweekly", "monthly", "cycle", "cycles", "day",
                     "days", "week", "weeks", "maintenance", "induction", "consolidation",
                     "twice", "once", "bid", "tid", "qid", "bd", "tds", "od"), SCHEDULE),
    **dict.fromkeys(("chemotherapy", "chemo", "radiotherapy", "radiation", "surgery",
                     "immunotherapy", "therapy", "treatment", "regimen"), COURSE),
    **dict.fromkeys(("mg", "g", "mcg", "ug", "kg", "m2", "ml", "iu", "unit", "units", "auc"),
                    "a unit"),
    **dict.fromkeys(("iv", "po", "sc", "sq", "subq", "im", "oral", "subcutaneous", "intravenous",
                     "intramuscular", "infusion", "injection"), "a route, not a drug"),
    **dict.fromkeys(("followed", "by", "on", "in", "of", "for", "at"),
                    "a joining word, not a drug"),
    **dict.fromkeys(("saline", "dextrose"), "a diluent, not an anticancer drug"),
    "arm": "a trial arm's label, not a drug",
    "hyaluronidase": HYALURONIDASE,
}
NOT_DRUG_SHAPES = (
    (re.compile(r"q[0-9]{0,2}[wd]"), SCHEDULE + " (q3w, qw, q2d)"),
    (re.compile(r"x[0-9]{1,3}"), SCHEDULE + " (x6: six cycles)"),
    (re.compile(r"c[0-9]{1,3}(d[0-9]{1,3})?"), SCHEDULE + " (C3, C3D1)"),
    (re.compile(r"d[0-9]{1,3}(-[0-9]{1,3})?"), SCHEDULE + " (D1, D1-14)"),
    (re.compile(r"hyaluronidase-[a-z]{4}"), HYALURONIDASE),
    (re.compile(r"[xq]"), SCHEDULE + " written with a space (x 6, q 3 weeks)"),
    (re.compile(r"[0-9].*"), "a dose or schedule fragment: a word that starts with a digit and "
                             "is not a drug code (3-weekly, 5FU)"),
)


@dataclass(frozen=True)
class LineRule:
    """How lines are reconstructed when the record does not state them. ``cancers`` are the
    file cancers the rule's paper covers; ``()`` is the default for every other cancer."""
    name: str
    window_days: int  # a drug started this many days or fewer after a line starts belongs to it
    gap_days: int     # more days than this without treatment start a new line
    cancers: tuple
    source: Source
    not_applied: str = ""  # parts of the paper's algorithm this rule does not apply
    population: str = ""   # the patients the paper validated it in

    def text(self) -> str:
        return (f"a drug started within {self.window_days} days of a line's start belongs to it; "
                f"a drug outside the line started later, or more than {self.gap_days} days "
                "without treatment, starts a new line")


RULES = (
    LineRule("Meng 2021, metastatic NSCLC", 28, 180,
             ("non-small cell lung cancer", "non-small cell lung", "nsclc"),
             Source(LITERATURE,
                    "Meng W et al. An automated line-of-therapy algorithm for adults with "
                    "metastatic non-small cell lung cancer: validation study using blinded manual "
                    "chart review. JMIR Med Inform 2021;9(10):e29017, doi:10.2196/29017 (the "
                    "refined algorithm: a regimen window of 28 days after the first drug, a gap "
                    "in therapy of 180 days; read 2026-11-16). The paper's substitution, "
                    "maintenance and gap exceptions are not applied here."),
             "the paper's drug substitutions, maintenance drugs and gap exceptions for some "
             "drug classes", "metastatic non-small cell lung cancer"),
    LineRule("default rule (placeholder)", 28, 120, (),
             Source(PLACEHOLDER,
                    "a 28-day window and a 120-day gap for every cancer without a verified rule "
                    "of its own; not validated for any cancer. The published rules are for NSCLC "
                    "and their gaps differ (60 days in Grady CB et al., Pharmacoepidemiol Drug "
                    "Saf 2024; 180 days in Meng W et al., JMIR Med Inform 2021)")),
)
DEFAULT = next(r for r in RULES if not r.cancers)
_SPLIT = re.compile(r"[+/,;]|\b(?:and|plus|with|then)\b", re.IGNORECASE)
_CODE = re.compile(r"[0-9]{1,2}-[a-z]{1,3}")  # a drug code such as 5-fu or 6-mp
_PARENS = re.compile(r"\([^()]{0,200}\)")
_ARM = re.compile(r"\barm [a-z0-9]{1,2}\b:?", re.IGNORECASE)  # a trial arm's label: "Arm A:"
# a dose: a number and a unit (with /m2, /kg, /day or /d), AUC 5 or AUC5, or a bare number
_DOSE = re.compile(
    r"\bauc ?[0-9]+(?:\.[0-9]+)?\b"
    r"|\b[0-9]+(?:\.[0-9]+)? ?(?:mg|g|mcg|ug|iu|units?|ml|auc)(?:/(?:m2|kg|day|d))?\b"
    r"|(?<![\w.-])[0-9]+(?:\.[0-9]+)?(?![\w-])", re.IGNORECASE)


def _plain(name: str) -> str:
    """A cancer's name compared without case, hyphens or extra spaces."""
    return " ".join(name.lower().replace("-", " ").split())


def rule_for(cancer: str) -> LineRule:
    """The rule whose paper covers ``cancer``, else the default."""
    name = _plain(cancer) if isinstance(cancer, str) else ""
    return next((r for r in RULES if name in {_plain(c) for c in r.cancers}), DEFAULT)


def _not_drug(word: str) -> bool:
    if word in NOT_DRUG_WORDS:
        return True
    if _CODE.fullmatch(word) and word.split("-")[1] not in NOT_DRUG_WORDS:  # 10-mg is no code
        return False
    return any(shape.fullmatch(word) for shape, _ in NOT_DRUG_SHAPES)


def _words(part: str) -> str:
    """A part of a course name without the words that are not drug names."""
    words = (w.strip(string.punctuation) for w in part.lower().split())  # quotes, brackets too
    return " ".join(w for w in words if any(ch.isalnum() for ch in w) and not _not_drug(w))


def _drugs(name, given, cancer: str) -> tuple[list[str], str]:
    """(the drugs, how they were got). ``given`` (details.drugs) when it names a drug. Else the
    course name is read: parentheses cut, doses removed, split on +, /, "," ";" and the words
    and, plus, with and then, words that are not drug names dropped; in each part the names the
    kit's list recognises are taken, and any words left are kept together as one more drug name,
    so a drug the list does not hold is kept."""
    from tumorkit.drugs import agents  # the shared list of drug names

    stated = (list(dict.fromkeys(n.strip().lower() for n in given
                                 if isinstance(n, str) and n.strip()))
              if isinstance(given, (list, tuple)) else [])
    if stated:
        return stated, DRUGS_STATED
    text = name.replace("\u00b2", "2") if isinstance(name, str) else ""
    text = _DOSE.sub(" ", _ARM.sub(" ", _PARENS.sub(" ", text)))
    out, known, unknown = [], False, False
    for part in _SPLIT.split(text):
        rest = _words(part)
        found = agents(rest, cancer)
        for drug in found:  # a name joined to another by a hyphen is taken out too
            rest = re.sub(r"(?<!\w)" + re.escape(drug) + r"(?!\w)", " ", rest)
        rest = _words(rest)
        known = known or bool(found)
        unknown = unknown or bool(rest)
        out += found + ([rest] if rest else [])
    how = (DRUGS_NONE if not out else DRUGS_PARTLY if known and unknown
           else DRUGS_RECOGNISED if known else DRUGS_SPLIT)
    return list(dict.fromkeys(out)), how


def _name_note(c: dict, line: dict | None = None) -> str:
    """What a reason adds about how the drugs of course ``c``, and of the courses already in the
    compared ``line``, were read, or ""."""
    said = []
    if c["drugs_from"] == DRUGS_NONE:
        said.append("no drug name could be read from the course name, so it was placed by its "
                    "dates alone")
    unsure = [x["id"] for x in [c] + (line["courses"] if line else [])
              if x["drugs_from"] in (DRUGS_PARTLY, DRUGS_SPLIT)]
    if unsure:
        said.append(f"drug names of {', '.join(dict.fromkeys(unsure))} were read from the course "
                    "name and not all are in the kit's list; set details.drugs to state them")
    return f" ({'; '.join(said)})" if said else ""


def courses(file: PatientFile) -> list[dict]:
    """Each active treatment entry as a course, in date order (undated last). ``drugs_from``
    says how its drugs were got: stated, recognised in the name, partly recognised in the name,
    split from the name, or no drug name read."""
    out = []
    for e in by_date(x for x in file.active if x.kind == "treatment"):
        d = e.details if isinstance(e.details, dict) else {}
        line, stop, intent = d.get("line"), d.get("stopped_for"), d.get("intent")
        drugs, drugs_from = _drugs(e.name, d.get("drugs"), file.cancer)
        out.append({
            "id": e.id, "name": e.name, "drugs": drugs, "drugs_from": drugs_from,
            "start": e.date if is_date(e.date) else None,
            "end": e.end_date if is_date(e.end_date) else NO_STOP,
            "intent": intent.strip() if isinstance(intent, str) else "",
            "line": line if isinstance(line, int) and not isinstance(line, bool) and line >= 1
            else None,
            "stopped_for": stop if isinstance(stop, str) and stop in STOP_REASONS else None})
    return out


def _days(a: str, b: str) -> int:
    return (date.fromisoformat(b) - date.fromisoformat(a)).days


def _end(line: dict):
    """The line's end from its dated courses: a date, NO_STOP, or None without one."""
    ends = [c["end"] for c in line["courses"] if c["start"]]
    if not ends:
        return None
    return NO_STOP if NO_STOP in ends else max(ends)


def _new_line_because(line: dict, c: dict, rule: LineRule) -> str:
    """Why course ``c`` starts a new line after ``line`` by ``rule``; "" when it belongs to it."""
    since = _days(line["start"], c["start"])
    if since <= rule.window_days:
        return ""
    new = [d for d in c["drugs"] if d not in line["drugs"]]
    if new:
        return (f"{', '.join(new)[:40]} started {since} days after the line's start, beyond the "
                f"{rule.window_days}-day window")
    end = _end(line)
    gap = 0 if end == NO_STOP else _days(end, c["start"])
    if gap > rule.gap_days:
        return f"{gap} days without treatment since {end}, more than the rule's {rule.gap_days}"
    return ""


def _line(number, how: str, first: dict) -> dict:
    return {"number": number, "how": how, "courses": [first], "drugs": list(first["drugs"]),
            "start": first["start"], "reasons": [], "placed": []}


def lines(file: PatientFile) -> list[dict]:
    """The lines of therapy in order of their start (undated last): number (None when the
    record's own numbers leave no room for it), drugs, start, end or NO_STOP, the courses in
    it, how it was decided and its evidence label."""
    cs = courses(file)
    rule = rule_for(file.cancer)
    stated: dict = {}
    for c in cs:
        if c["line"] is None:
            continue
        if c["line"] in stated:
            stated[c["line"]]["courses"].append(c)
        else:
            stated[c["line"]] = _line(c["line"], STATED, c)
    out = list(stated.values())
    for x in out:
        dated = [c["start"] for c in x["courses"] if c["start"]]
        x["start"] = min(dated) if dated else None
        x["drugs"] = list(dict.fromkeys(d for c in x["courses"] for d in c["drugs"]))
    unstated = [c for c in cs if c["line"] is None and c["start"]]
    mixed = bool(stated) and bool(unstated)
    for c in unstated:  # in start order
        before = [x for x in out if x["start"] and x["start"] <= c["start"]]
        current = max(before, key=lambda x: x["start"]) if before else None
        why = _new_line_because(current, c, rule) if current else "the first course in the record"
        if why:
            x = _line(None, f"reconstructed by {rule.name}", c)
            x["reasons"].append(f"{c['id']} starts it: {why}{_name_note(c, current)}")
            out.append(x)
            continue
        current["courses"].append(c)
        current["placed"].append(c["id"])
        current["drugs"] += [d for d in c["drugs"] if d not in current["drugs"]]
        current["reasons"].append(
            f"{c['id']} belongs to it by {rule.name}{_name_note(c, current)}")
    out.sort(key=lambda x: (x["start"] is None, x["start"] or "",
                            x["number"] if x["number"] is not None else 0))
    used, previous = set(stated), 0
    note = (f"Only some courses state their line: the stated lines were kept as the record gives "
            f"them and the other courses were placed by {rule.name}." if mixed else "")
    for x in out:
        if x["number"] is not None:
            previous = x["number"]
        elif previous + 1 in used:
            x["reasons"].append(f"not numbered: the record states line {previous + 1} for other "
                                "courses")
        else:
            previous = x["number"] = previous + 1
            used.add(previous)
        if x["how"] == STATED and x["placed"]:
            x["how"] = f"{STATED}; {', '.join(x['placed'])} placed in it by {rule.name}"
        x["label"] = _label(x)
        x["evidence"] = OBSERVED if x["how"] == STATED else INFERENCE
        x["rule"] = "" if x["how"] == STATED else rule.name
        x["uncertainty_note"] = "" if x["how"] == STATED else _uncertainty(rule)
        if x["how"] != STATED and rule.not_applied:
            x["reasons"].append(f"not applied from {rule.name}: {rule.not_applied}")
        x["drugs_from"] = list(dict.fromkeys(c["drugs_from"] for c in x["courses"]))
        x["end"] = _end(x)
        x["stopped_for"] = list(dict.fromkeys(c["stopped_for"] for c in x["courses"]
                                              if c["stopped_for"]))
        x["note"] = note
        del x["placed"]
    return out


def _uncertainty(rule: LineRule) -> str:
    out = (f"where the line begins and ends depends on the window and gap of {rule.name}; "
           "another published rule can draw it otherwise")
    return out + (f"; not applied here: {rule.not_applied}" if rule.not_applied else "")


def _label(x: dict) -> str:
    if x["number"] is not None:
        return f"Line {x['number']}"
    return f"Unnumbered line ({x['courses'][0]['id']})"


def _unplaced(file: PatientFile) -> list[dict]:
    """Courses with no start date and no stated line: no rule can place them."""
    return [c for c in courses(file) if c["start"] is None and c["line"] is None]


def _last_date(file: PatientFile):
    """The latest date of any active entry (a start or an end), or None."""
    dates = [d for e in file.active for d in (e.date, e.end_date) if is_date(d)]
    return max(dates, default=None)


def _durations(file: PatientFile, ls: list[dict]) -> list[dict]:
    last = _last_date(file)
    dated = [x for x in ls if x["start"]]
    out = []
    for x in ls:
        row = {"line": x["number"], "label": x["label"], "start": x["start"], "end": x["end"],
               "ongoing": x["end"] == NO_STOP, "days_on_treatment": None, "days_to_next": None,
               "next": "open", "course_ids": [c["id"] for c in x["courses"]], "reasons": []}
        undated = [c["id"] for c in x["courses"] if not c["start"]]
        if undated:
            verbs = ("has", "is") if len(undated) == 1 else ("have", "are")
            row["reasons"].append(f"{', '.join(undated)} {verbs[0]} no start date and "
                                  f"{verbs[1]} left out of the arithmetic")
        if not x["start"]:
            row["reasons"].append("no course in this line has a start date")
        else:
            to = last if row["ongoing"] else x["end"]
            row["days_on_treatment"] = n = _days(x["start"], to)
            if row["ongoing"]:
                row["reasons"].append(
                    f"{n} days to {show_date(file, to)}, the file's last dated entry; no stop date "
                    "is recorded, so the true time on treatment may be shorter or longer")
            k = dated.index(x)
            if k + 1 < len(dated):
                after = dated[k + 1]
                row["days_to_next"] = _days(x["start"], after["start"])
                row["next"] = after["label"]
                if row["ongoing"]:
                    row["reasons"].append(f"{after['label']} began on "
                                          f"{show_date(file, after['start'])}; this line's stop "
                                          "is not recorded")
        out.append(row)
    for c in _unplaced(file):
        out.append({"line": None, "label": f"Course {c['name'][:40]}", "start": None,
                    "end": c["end"], "ongoing": False, "days_on_treatment": None,
                    "days_to_next": None, "next": "open", "course_ids": [c["id"]],
                    "reasons": ["no start date and no stated line: not placed in a line and "
                                "left out of the arithmetic"]})
    return out


def durations(file: PatientFile) -> list[dict]:
    """Per line: days on treatment, and days from its start to the next line's start ("open"
    when there is none). A line with no stop date recorded is measured to the file's last dated
    entry and says so (``ongoing`` is true). A course with no start date is listed with the
    reason it is left out of the arithmetic."""
    return _durations(file, lines(file))


def _marks(file: PatientFile) -> list[dict]:
    out = []
    for e in file.active:
        t = e.details.get("type") if isinstance(e.details, dict) else None
        if e.kind == "event" and isinstance(t, str) and t in EVENT_TYPES and is_date(e.date):
            out.append({"kind": "event", "date": e.date, "label": f"{t}: {e.name[:40]}",
                        "entry_ids": [e.id]})
    workbench.load_all()  # other workbenches: used when registered, skipped when absent
    response = workbench.REGISTRY.get("response")
    for f in response.findings(file) if response else ():
        when = f.key.removeprefix("response:")
        if f.key.startswith("response:") and is_date(when):
            n = f.detail.get("course")
            course = f" (response course {n})" if isinstance(n, int) and n > 1 else ""
            out.append({"kind": "response", "date": when,
                        "label": f"response {f.detail.get('value', '')}".strip() + course,
                        "entry_ids": list(f.entry_ids)})
    labs = workbench.REGISTRY.get("labs")
    for a in labs.alerts(file) if labs else ():
        if ":rise:" in a.key and is_date(a.date):
            out.append({"kind": "marker", "date": a.date, "label": a.what,
                        "entry_ids": [a.opens[1]] if a.opens[1] else []})
    return sorted(out, key=lambda m: (m["date"], m["kind"]))


def swimmer(file: PatientFile) -> dict:
    """Plain data for a swimmer chart of this patient: ``bars`` (the dated lines, one with no
    stop date recorded drawn to the file's last dated entry) and ``marks`` (typed events,
    response time points and raised marker alerts), each with its date, day, label, the entry
    ids behind it and ``on_line``, the label of the bar running at its date."""
    ls = lines(file)
    last = _last_date(file)
    bars = []
    # the durations list the lines first, then the courses no rule could place
    for x, row in zip(ls, _durations(file, ls), strict=False):
        if not x["start"]:
            continue
        end = last if x["end"] == NO_STOP else x["end"]
        bars.append({"line": x["number"], "label": x["label"], "start": x["start"], "end": end,
                     "start_day": day_of(file, x["start"]), "end_day": day_of(file, end),
                     "ongoing": x["end"] == NO_STOP, "drugs": x["drugs"], "how": x["how"],
                     "evidence": x["evidence"], "stopped_for": x["stopped_for"],
                     "days_on_treatment": row["days_on_treatment"],
                     "entry_ids": [c["id"] for c in x["courses"]]})
    marks = _marks(file)
    for m in marks:
        m["day"] = day_of(file, m["date"])
        on = [b for b in bars if b["start"] <= m["date"] <= b["end"]]
        m["on_line"] = max(on, key=lambda b: b["start"])["label"] if on else ""
    return {"bars": bars, "marks": marks}


def _key(x: dict) -> str:
    if x["number"] is not None:
        return f"treatment:line:{x['number']}"
    return f"treatment:line:unnumbered:{x['courses'][0]['id']}"


def _span(file: PatientFile, x: dict) -> str:
    if not x["start"]:
        return "no start date"
    if x["end"] == NO_STOP:
        return f"from {show_date(file, x['start'])}, {NO_STOP}"
    return f"{show_date(file, x['start'])} to {show_date(file, x['end'])}"


def _names(x: dict) -> str:
    return ", ".join(d[:40] for d in x["drugs"]) or "no drug named"


def _text(file: PatientFile, x: dict) -> str:
    stop = f"; stopped for {', '.join(x['stopped_for'])}" if x["stopped_for"] else ""
    return f"{x['label']} ({x['how']}): {_names(x)}, {_span(file, x)}{stop}."


def _detail(x: dict, row: dict) -> dict:
    out = {"value": row["days_on_treatment"], "unit": "days on treatment", "how": x["how"],
           "stop_recorded": x["end"] != NO_STOP}
    if x["uncertainty_note"]:
        out["uncertainty_note"] = x["uncertainty_note"]
    return out


def findings(file: PatientFile) -> list[Finding]:
    ls = lines(file)
    rows = _durations(file, ls)
    out = [Finding(_key(x), _text(file, x), x["evidence"], "treatment",
                   tuple(c["id"] for c in x["courses"]), _detail(x, r))
           for x, r in zip(ls, rows, strict=False)]  # the lines, not unplaced
    dated = [x for x in ls if x["start"]]
    on = [x for x in dated if x["end"] == NO_STOP]
    if on:
        x = max(on, key=lambda y: y["start"])
        text = (f"Latest line with no stop date recorded: {x['label']} ({x['how']}), "
                f"{_names(x)}, since {show_date(file, x['start'])}.")
    elif dated:
        x = max(dated, key=lambda y: y["end"])
        text = (f"Every line has a stop date; the latest to end is {x['label']} ({x['how']}), on "
                f"{show_date(file, x['end'])}.")
    else:
        return out
    out.append(Finding("treatment:current", text, x["evidence"], "treatment",
                       tuple(c["id"] for c in x["courses"]),
                       {"line": x["number"], "stop_recorded": x["end"] != NO_STOP}))
    return out


def alerts(file: PatientFile) -> list:
    """None: this workbench describes the course of treatment and raises nothing."""
    return []


def summary(file: PatientFile) -> dict:
    cs = courses(file)
    if not cs:
        return {"headline": "No treatment recorded", "lines": [], "count": 0}
    ls = lines(file)
    on = [x for x in ls if x["start"] and x["end"] == NO_STOP]
    now = (f", {max(on, key=lambda y: y['start'])['label']} with no stop date recorded" if on
           else ", every line with a stop date")
    unplaced = _unplaced(file)
    notes = [ls[0]["note"]] if ls and ls[0]["note"] else []
    if unplaced:
        notes.append(f"{count(len(unplaced), 'course', 'courses')} without a start date not "
                     "placed in a line.")
    return {"headline": count(len(ls), "line of therapy", "lines of therapy") + now,
            "lines": [f.text for f in findings(file)] + notes, "count": len(cs)}


def _applies_to(r: LineRule) -> str:
    if not r.cancers:
        return "every cancer without a rule of its own"
    names = f"files whose cancer is named {', '.join(r.cancers)}"
    return f"{r.population}, the paper's population ({names})" if r.population else names


def methods() -> list[dict]:
    rows = [{"rule": "a line the record states is kept as stated", "source": None,
             "status": IMPLEMENTED, "applies_to": "every cancer"}]
    for r in RULES:
        rows.append({"rule": f"{r.name}: {r.text()}", "source": r.source, "status": IMPLEMENTED,
                     "applies_to": _applies_to(r)})
    rows.append({"rule": "time on treatment: a line's start to its end; a line with no stop date "
                         "recorded to the file's last dated entry, said so; time to next "
                         "treatment: a line's start to the next line's start, open when there is "
                         "none",
                 "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"})
    return rows


WORKBENCH = register(Workbench(
    key="treatment", title="Treatment", kinds=("treatment",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.treatment:render"))
