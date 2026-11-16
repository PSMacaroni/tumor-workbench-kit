"""Treatment: the lines of therapy in a file, how long each ran, what ended it, and the data for a
swimmer lane of one patient's course. It describes what the record holds; it never says what to
give next.

A line the record states (``details.line``) is kept as stated: observed. A course whose line the
record does not state is placed by a ``LineRule``: model inference. Drugs started within the
rule's window after a line starts belong to that line; a drug outside the line started later, or
a gap without treatment longer than the rule's gap, starts a new line. The published rules come
from one cancer each and their gaps differ, so a rule applies only to the cancers its paper
covers and every other cancer gets one default rule whose numbers are placeholders.
"""

from __future__ import annotations

import re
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
ONGOING = "ongoing"


@dataclass(frozen=True)
class LineRule:
    """How lines are reconstructed when the record does not state them. ``cancers`` are the
    file cancers the rule's paper covers; ``()`` is the default for every other cancer."""
    name: str
    window_days: int  # a drug started this many days or fewer after a line starts belongs to it
    gap_days: int     # more days than this without treatment start a new line
    cancers: tuple
    source: Source

    def text(self) -> str:
        return (f"a drug started within {self.window_days} days of a line's start belongs to it; "
                f"a drug outside the line started later, or more than {self.gap_days} days "
                "without treatment, starts a new line")


RULES = (
    LineRule("Meng 2021, NSCLC", 28, 180,
             ("non-small cell lung cancer", "non-small cell lung", "nsclc"),
             Source(LITERATURE,
                    "Meng W et al. An automated line-of-therapy algorithm for adults with "
                    "metastatic non-small cell lung cancer: validation study using blinded manual "
                    "chart review. JMIR Med Inform 2021;9(10):e29017, doi:10.2196/29017 (the "
                    "refined algorithm: a regimen window of 28 days after the first drug, a gap "
                    "in therapy of 180 days; read 2026-11-16). The paper's substitution, "
                    "maintenance and gap exceptions are not applied here.")),
    LineRule("default rule (placeholder)", 28, 120, (),
             Source(PLACEHOLDER,
                    "a 28-day window and a 120-day gap for every cancer without a verified rule "
                    "of its own; not validated for any cancer. The published rules are for NSCLC "
                    "and their gaps differ (60 days in Grady CB et al., Pharmacoepidemiol Drug "
                    "Saf 2024; 180 days in Meng W et al., JMIR Med Inform 2021)")),
)
DEFAULT = next(r for r in RULES if not r.cancers)
_SPLIT = re.compile(r"[+/,]")


def _plain(name: str) -> str:
    """A cancer's name compared without case, hyphens or extra spaces."""
    return " ".join(name.lower().replace("-", " ").split())


def rule_for(cancer: str) -> LineRule:
    """The rule whose paper covers ``cancer``, else the default."""
    name = _plain(cancer) if isinstance(cancer, str) else ""
    return next((r for r in RULES if name in {_plain(c) for c in r.cancers}), DEFAULT)


def _drugs(name: str, given) -> list[str]:
    """``given`` (details.drugs) when it names a drug, else ``name`` split on +, / and ","; lower
    case, stripped, each once."""
    def clean(names):
        return list(dict.fromkeys(n.strip().lower() for n in names
                                  if isinstance(n, str) and n.strip()))
    out = clean(given) if isinstance(given, (list, tuple)) else []
    return out or clean(_SPLIT.split(name if isinstance(name, str) else ""))


def courses(file: PatientFile) -> list[dict]:
    """Each active treatment entry as a course, in date order (undated last)."""
    out = []
    for e in by_date(x for x in file.active if x.kind == "treatment"):
        d = e.details if isinstance(e.details, dict) else {}
        line, stop, intent = d.get("line"), d.get("stopped_for"), d.get("intent")
        out.append({
            "id": e.id, "name": e.name, "drugs": _drugs(e.name, d.get("drugs")),
            "start": e.date if is_date(e.date) else None,
            "end": e.end_date if is_date(e.end_date) else ONGOING,
            "intent": intent.strip() if isinstance(intent, str) else "",
            "line": line if isinstance(line, int) and not isinstance(line, bool) and line >= 1
            else None,
            "stopped_for": stop if isinstance(stop, str) and stop in STOP_REASONS else None})
    return out


def _days(a: str, b: str) -> int:
    return (date.fromisoformat(b) - date.fromisoformat(a)).days


def _end(line: dict):
    """The line's end from its dated courses: a date, "ongoing", or None without one."""
    ends = [c["end"] for c in line["courses"] if c["start"]]
    if not ends:
        return None
    return ONGOING if ONGOING in ends else max(ends)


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
    gap = 0 if end == ONGOING else _days(end, c["start"])
    if gap > rule.gap_days:
        return f"{gap} days without treatment since {end}, more than the rule's {rule.gap_days}"
    return ""


def _line(number, how: str, first: dict) -> dict:
    return {"number": number, "how": how, "courses": [first], "drugs": list(first["drugs"]),
            "start": first["start"], "reasons": [], "placed": []}


def lines(file: PatientFile) -> list[dict]:
    """The lines of therapy in order of their start (undated last): number (None when the
    record's own numbers leave no room for it), drugs, start, end or "ongoing", the courses in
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
            x["reasons"].append(f"{c['id']} starts it: {why}")
            out.append(x)
            continue
        current["courses"].append(c)
        current["placed"].append(c["id"])
        current["drugs"] += [d for d in c["drugs"] if d not in current["drugs"]]
        current["reasons"].append(f"{c['id']} belongs to it by {rule.name}")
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
        x["end"] = _end(x)
        x["stopped_for"] = list(dict.fromkeys(c["stopped_for"] for c in x["courses"]
                                              if c["stopped_for"]))
        x["note"] = note
        del x["placed"]
    return out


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
               "ongoing": x["end"] == ONGOING, "days_on_treatment": None, "days_to_next": None,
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
            row["days_on_treatment"] = _days(x["start"], to)
            if row["ongoing"]:
                row["reasons"].append(f"ongoing: measured to the file's last dated entry ({to})")
            k = dated.index(x)
            if k + 1 < len(dated):
                after = dated[k + 1]
                row["days_to_next"] = _days(x["start"], after["start"])
                row["next"] = after["label"]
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
    when there is none). An ongoing line is measured to the file's last dated entry. A course
    with no start date is listed with the reason it is left out of the arithmetic."""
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
    """Plain data for a swimmer chart of this patient: ``bars`` (the dated lines, an ongoing one
    drawn to the file's last dated entry) and ``marks`` (typed events, response time points and
    raised marker alerts), each with its date, day, label and the entry ids behind it."""
    ls = lines(file)
    last = _last_date(file)
    bars = []
    # the durations list the lines first, then the courses no rule could place
    for x, row in zip(ls, _durations(file, ls), strict=False):
        if not x["start"]:
            continue
        end = last if x["end"] == ONGOING else x["end"]
        bars.append({"line": x["number"], "label": x["label"], "start": x["start"], "end": end,
                     "start_day": day_of(file, x["start"]), "end_day": day_of(file, end),
                     "ongoing": x["end"] == ONGOING, "drugs": x["drugs"], "how": x["how"],
                     "evidence": x["evidence"], "stopped_for": x["stopped_for"],
                     "days_on_treatment": row["days_on_treatment"],
                     "entry_ids": [c["id"] for c in x["courses"]]})
    marks = _marks(file)
    for m in marks:
        m["day"] = day_of(file, m["date"])
        on = [b for b in bars if b["start"] <= m["date"] <= b["end"]]
        m["line"] = max(on, key=lambda b: b["start"])["label"] if on else ""
    return {"bars": bars, "marks": marks}


def _key(x: dict) -> str:
    if x["number"] is not None:
        return f"treatment:line:{x['number']}"
    return f"treatment:line:unnumbered:{x['courses'][0]['id']}"


def _span(file: PatientFile, x: dict) -> str:
    if not x["start"]:
        return "no start date"
    end = x["end"] if x["end"] == ONGOING else show_date(file, x["end"])
    return f"{show_date(file, x['start'])} to {end}"


def _text(file: PatientFile, x: dict) -> str:
    stop = f"; stopped for {', '.join(x['stopped_for'])}" if x["stopped_for"] else ""
    drugs = ", ".join(x["drugs"]) or "no drug named"
    return f"{x['label']} ({x['how']}): {drugs}, {_span(file, x)}{stop}."


def _detail(x: dict, row: dict) -> dict:
    out = {"value": row["days_on_treatment"], "unit": "days on treatment", "how": x["how"]}
    if x["evidence"] == INFERENCE:
        out["uncertainty_note"] = (f"where the line begins and ends depends on the window and "
                                   f"gap of {x['rule']}; another published rule can draw it "
                                   "otherwise")
    return out


def findings(file: PatientFile) -> list[Finding]:
    ls = lines(file)
    rows = _durations(file, ls)
    out = [Finding(_key(x), _text(file, x), x["evidence"], "treatment",
                   tuple(c["id"] for c in x["courses"]), _detail(x, r))
           for x, r in zip(ls, rows, strict=False)]  # the lines, not unplaced
    dated = [x for x in ls if x["start"]]
    on = [x for x in dated if x["end"] == ONGOING]
    if on:
        x = max(on, key=lambda y: y["start"])
        drugs = ", ".join(x["drugs"]) or "no drug named"
        text = (f"Current line: {x['label']} ({x['how']}), {drugs}, ongoing since "
                f"{show_date(file, x['start'])}.")
    elif dated:
        x = max(dated, key=lambda y: y["end"])
        text = (f"No line is ongoing; the latest to end is {x['label']} ({x['how']}), on "
                f"{show_date(file, x['end'])}.")
    else:
        return out
    out.append(Finding("treatment:current", text, x["evidence"], "treatment",
                       tuple(c["id"] for c in x["courses"]), {"line": x["number"]}))
    return out


def alerts(file: PatientFile) -> list:
    """None: this workbench describes the course of treatment and raises nothing."""
    return []


def summary(file: PatientFile) -> dict:
    cs = courses(file)
    if not cs:
        return {"headline": "No treatment recorded", "lines": [], "count": 0}
    ls = lines(file)
    on = [x for x in ls if x["start"] and x["end"] == ONGOING]
    now = f", {max(on, key=lambda y: y['start'])['label']} ongoing" if on else ", none ongoing"
    unplaced = _unplaced(file)
    notes = [ls[0]["note"]] if ls and ls[0]["note"] else []
    if unplaced:
        notes.append(f"{count(len(unplaced), 'course', 'courses')} without a start date not "
                     "placed in a line.")
    return {"headline": count(len(ls), "line of therapy", "lines of therapy") + now,
            "lines": [f.text for f in findings(file)] + notes, "count": len(cs)}


def methods() -> list[dict]:
    rows = [{"rule": "a line the record states is kept as stated", "source": None,
             "status": IMPLEMENTED, "applies_to": "every cancer"}]
    for r in RULES:
        rows.append({"rule": f"{r.name}: {r.text()}", "source": r.source, "status": IMPLEMENTED,
                     "applies_to": ", ".join(r.cancers) if r.cancers else
                     "every cancer without a rule of its own"})
    rows.append({"rule": "time on treatment: a line's start to its end, an ongoing line to the "
                         "file's last dated entry; time to next treatment: a line's start to the "
                         "next line's start, open when there is none",
                 "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"})
    return rows


WORKBENCH = register(Workbench(
    key="treatment", title="Treatment", kinds=("treatment",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.treatment:render"))
