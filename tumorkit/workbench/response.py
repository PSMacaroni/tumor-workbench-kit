"""Response assessment: the RECIST 1.1 arithmetic on the lesion measurements recorded at each
scan (Eisenhauer EA et al., Eur J Cancer 2009;45:228-247, doi:10.1016/j.ejca.2008.10.026).

What a trialist computes by hand: the target sum, the baseline and the nadir, the percent
changes, the response at each time point (the paper's Tables 1 and 2) and the best overall
response with and without confirmation (Table 3). Everything here is computed from the recorded
measurements; it is not a radiologist's read, and it never chooses the target lesions.

Response is assessed per course, one course per line of treatment, as trials assess each line
against its own baseline; the paper defines the arithmetic within one line. A new course starts
at a treatment that starts after the course in progress reached progressive disease, or whose
``details.line`` is greater than that course's line (when both are stated). Its baseline is the
last scan on or before that treatment's start.

A scan's lesions are ``details.lesions`` of an imaging entry (``tumorkit/model.py``). The words
for a lesion's ``state`` (``STATES``) and the roles that take each (``ROLE_STATES``):

    measured                 a target with its size in ``mm``
    too small                a target present but too small to measure: 5 mm (section 4.3.2),
                             or its ``mm`` when one is given anyway
    absent                   gone: 0 mm for a target
    not evaluable            not assessed at this scan
    present                  a non-target lesion still there, or a new lesion
    unequivocal progression  a non-target lesion that has unequivocally progressed (4.3.3-4.3.4)

No state reads as "measured" for a target and "present" otherwise. A word that is not one of
these, or not one for the lesion's role, or a state that is not text, makes that lesion not
evaluable; ``checks`` lists it. Baseline disease is what a course's baseline records in a state
other than absent; a lesion it records as absent, seen again, is a new lesion of the course.
Within a course, a lesion of its baseline disease is never a new lesion:
one the baseline records as new is baseline disease, followed as a non-target, and a baseline
lesion recorded as new later keeps its baseline role.
Section numbers in the texts below are the paper's.
"""

from __future__ import annotations

from datetime import date as _date
from fractions import Fraction

from tumorkit.model import (
    GUIDELINE,
    IMPLEMENTED,
    LESION_ROLES,
    LESION_STATES,
    OBSERVED,
    PLACEHOLDER,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    finite,
    show_date,
)
from tumorkit.workbench import Workbench, register

SOURCE = Source(GUIDELINE, "RECIST 1.1 (Eisenhauer et al., Eur J Cancer 2009)")
BASIS = "computed from recorded measurements, not a radiologist's read"
STATES = LESION_STATES  # the six words of the model's contract, in its order
ROLE_STATES = {"target": ("measured", "too small", "absent", "not evaluable"),
               "non-target": ("present", "absent", "not evaluable", "unequivocal progression"),
               "new": ("present", "absent", "not evaluable")}
DEFAULT_STATE = {"target": "measured", "non-target": "present", "new": "present"}
CR, PR, SD, PD, NE, NON_CR_NON_PD = "CR", "PR", "SD", "PD", "NE", "non-CR/non-PD"
NAMES = {CR: "complete response", PR: "partial response", SD: "stable disease",
         PD: "progressive disease", NE: "not evaluable", NON_CR_NON_PD: "non-CR/non-PD"}
RANK = {CR: 5, PR: 4, SD: 3, NON_CR_NON_PD: 3, PD: 2, NE: 1}
TOO_SMALL_MM = 5        # 4.3.2
MEASURABLE_MM = 10      # 3.1.1, on CT with slices of 5 mm or less
NODE_TARGET_MM = 15     # 3.1.1, 4.2: short axis
NODE_NORMAL_MM = 10     # 4.2, 4.3.1: under this a node is normal
MAX_TARGETS, MAX_PER_ORGAN = 5, 2  # 4.2
BASELINE_MAX_DAYS = 28  # 3.2.1: no more than 4 weeks before treatment starts
CONFIRM_DAYS = 28       # 4.4.3: confirmation generally 4 weeks later
CONFIRM_SOURCE = Source(GUIDELINE, "RECIST 1.1 section 4.4.3: a response is confirmed at a later "
                                   "time point as the protocol specifies, generally 4 weeks")
MIN_STABLE_DAYS = 42
MIN_STABLE_SOURCE = Source(PLACEHOLDER, "42 days: RECIST 1.1 leaves the minimum for stable disease "
                                        "to the protocol (in general not less than 6 to 8 weeks, "
                                        "section 4.6.1); use the protocol's own value")
BASELINE_SOURCE = Source(PLACEHOLDER, "the kit's rule: the last scan on or before the first "
                                      "treatment's start, else the first scan; a new course, with "
                                      "its own baseline, at a later line or a treatment started "
                                      "after progression")
NOT_COVERED = {"lymphoma": "RECIST 1.1 is not intended for lymphoma, which has its own "
                           "criteria (section 2)"}


def _q(x) -> Fraction:
    """A measurement as an exact number, so 30.0 percent is 30 percent at the boundary."""
    return Fraction(str(x))


def _mm(x) -> str:
    return f"{float(x):g} mm"


def _ids(ids) -> str:
    return ", ".join(i[:40] for i in ids)


def _days(a: str, b: str) -> int:
    return (_date.fromisoformat(b) - _date.fromisoformat(a)).days


def applies(file: PatientFile) -> bool:
    """False for a cancer the criteria do not cover."""
    return not any(word in file.cancer for word in NOT_COVERED)


def _not_covered(file: PatientFile) -> str:
    return next(why for word, why in NOT_COVERED.items() if word in file.cancer)


def _lesions(details) -> list[dict]:
    """The well-formed lesions of a scan; anything else is left out, so an edited file cannot
    break the engine."""
    raw = details.get("lesions") if isinstance(details, dict) else None
    out = []
    for x in raw if isinstance(raw, (list, tuple)) else ():
        if not (isinstance(x, dict) and isinstance(x.get("id"), str) and x["id"].strip()
                and x.get("role") in LESION_ROLES):
            continue
        mm, state, site = x.get("mm"), x.get("state"), x.get("site")
        out.append({"id": x["id"].strip(), "role": x["role"], "node": x.get("node") is True,
                    "site": site.strip() if isinstance(site, str) else "",
                    "mm": mm if finite(mm) and mm >= 0 else None,
                    "state": ("" if state is None else " ".join(state.lower().split())
                              if isinstance(state, str) else str(state)[:40])})  # 3: unknown
    return out


def _state(lesion: dict) -> str | None:
    """The state the engine reads: the role's default when none is given, None for a word that
    is not one for this role."""
    s = lesion["state"] or DEFAULT_STATE[lesion["role"]]
    return s if s in ROLE_STATES[lesion["role"]] else None


def assessments(file: PatientFile) -> list[dict]:
    """The dated scans that carry lesions, in date order. Imaging entries of the same date are
    one assessment; a lesion id given twice on a date counts once (``checks`` says so)."""
    groups: dict = {}
    for e in by_date(x for x in file.active if x.kind == "imaging" and x.date):
        found = _lesions(e.details)
        if not found:
            continue
        g = groups.setdefault(e.date, {"date": e.date, "entry_ids": (), "lesions": [],
                                       "repeated": []})
        g["entry_ids"] += (e.id,)
        have = {x["id"] for x in g["lesions"]}
        for x in found:
            (g["repeated"] if x["id"] in have else g["lesions"]).append(x)
            have.add(x["id"])
    return list(groups.values())


def _line(t) -> int | None:
    line = t.details.get("line") if isinstance(t.details, dict) else None
    return line if isinstance(line, int) and not isinstance(line, bool) and line >= 1 else None


def _value(lesion: dict | None):
    """A target lesion's contribution to the sum, or None when it was not measured."""
    state = None if lesion is None else _state(lesion)
    if state == "absent":
        return _q(0)
    if state == "too small":
        return _q(TOO_SMALL_MM if lesion["mm"] is None else lesion["mm"])
    if state == "measured" and lesion["mm"] is not None:
        return _q(lesion["mm"])
    return None


THRESHOLDS_PCT = (-30.0, 20.0)


def _pct(now, ref):
    """Percent change to one decimal; to two (or unrounded) when one decimal would show a
    threshold the exact figure does not reach, so -29.96 never shows as -30.0."""
    if now is None or not ref:
        return None
    v = float(100 * (now - ref) / ref)
    r = round(v, 1)
    if r in THRESHOLDS_PCT and v != r:
        r = round(v, 2) if round(v, 2) != r else v
    return r


def _course(file, n: int, points: list, j: int, how: str, started, line) -> dict:
    """A course of assessment from the baseline ``points[j]``; ``started`` is the treatment
    whose start it counts stable disease from, or None (from the baseline scan)."""
    base = points[j]
    # baseline disease is what the baseline records in a state other than absent; within a course
    # it is never new, and one the baseline records as new is followed as a non-target. A lesion
    # the baseline records as absent is not baseline disease: seen again, it is a new lesion.
    disease = [x for x in base["lesions"] if _state(x) != "absent"]
    roles = {x["id"]: "non-target" if x["role"] == "new" else x["role"] for x in disease}
    targets = {x["id"]: x for x in disease if x["role"] == "target"}
    vals = {k: _value(x) for k, x in targets.items()}
    missing = [k for k, v in vals.items() if v is None]
    b_sum = sum(v for v in vals.values() if v is not None)
    start = started.date if started is not None else base["date"]
    return {"n": n, "index": j, "base": base, "how": how, "line": line, "start": start,
            "start_basis": (f"the start of {started.name[:40]} ({show_date(file, start)})"
                            if started is not None else
                            f"the baseline scan ({show_date(file, start)})"),
            "started": started, "targets": targets, "roles": roles,
            "absent": {x["id"] for x in base["lesions"]} - set(roles),
            "others": {x["id"]: _as(roles, x) for x in disease
                       if roles[x["id"]] == "non-target"},
            "b_sum": b_sum, "base_missing": missing,
            "history": [] if missing else [(b_sum, base)],  # complete sums: the nadir among them
            "had_cr": False, "pd_date": None}


def _seen_again(x: dict) -> bool:
    """A lesion the baseline recorded as absent, recorded here as disease: unequivocal
    progression whatever its size; else present, too small or measured above 0, except a node
    under 10 mm short axis (or too small to measure), which is normal (section 4.2)."""
    state = _state(x)
    if state == "unequivocal progression":
        return True  # the reader's call; no measurement unsays it
    if x["node"] and (state == "too small" or (x["mm"] is not None and x["mm"] < NODE_NORMAL_MM)):
        return False
    return state in ("present", "too small") or (state == "measured" and bool(x["mm"]))


def _as(roles: dict, x: dict) -> dict:
    """A lesion recorded as new that the course's baseline holds, in its role at the baseline
    (a target's "present" or blank state reads as measured)."""
    role = roles.get(x["id"])
    if x["role"] != "new" or role is None:
        return x
    state = "measured" if role == "target" and x["state"] in ("", "present") else x["state"]
    return {**x, "role": role, "state": state}


def _first(file, points: list, treatments: list, baseline) -> dict:
    """Course 1: the scan ``baseline`` names (an entry id), else the last scan on or before the
    first treatment's start, else the first scan."""
    first = treatments[0] if treatments else None
    note = ""
    if baseline is not None:
        j = next((k for k, p in enumerate(points) if baseline in p["entry_ids"]), None)
        if j is not None:
            how = f"the scan chosen ({show_date(file, points[j]['date'])})"
            started = first if first and first.date >= points[j]["date"] else None
            return _course(file, 1, points, j, how, started, _line(first) if first else None)
        note = f"entry {str(baseline)[:40]!r} is not a scan with lesions, so the rule was used: "
    before = [k for k, p in enumerate(points) if first and p["date"] <= first.date]
    if before:
        j = before[-1]
        how = (f"the last scan on or before the first treatment's start ({first.name[:40]}, "
               f"{show_date(file, first.date)})")
    else:
        j = 0
        how = ("the first scan (no treatment recorded)" if first is None else
               "the first scan (none is on or before the first treatment's start)")
    started = first if first and first.date >= points[j]["date"] else None
    return _course(file, 1, points, j, note + how, started, _line(first) if first else None)


def _new_course(file, c: dict, t) -> str:
    """Why the treatment ``t`` starts a new course after ``c``, or "" when it does not."""
    if t.date <= c["base"]["date"]:
        return ""
    if c["pd_date"] and t.date >= c["pd_date"]:
        return f"started after progression on {show_date(file, c['pd_date'])}"
    if _line(t) and c["line"] and _line(t) > c["line"]:
        return f"line {_line(t)}, after line {c['line']}"
    return ""


def _run(file: PatientFile, baseline=None) -> tuple[list, list]:
    """(every time point, every course), the courses in order."""
    points = assessments(file)
    if not applies(file) or not points:
        return [], []
    treatments = by_date(e for e in file.active if e.kind == "treatment" and e.date)
    c = _first(file, points, treatments, baseline)
    runs, out, pending = [c], [], treatments[1:]
    for p in points[c["index"] + 1:]:
        while pending and pending[0].date < p["date"]:  # a same-day scan is the new baseline
            t = pending.pop(0)
            why = _new_course(file, c, t)
            if why:
                j = max(k for k, q in enumerate(points) if q["date"] <= t.date)
                how = (f"the last scan on or before the start of {t.name[:40]} "
                       f"({show_date(file, t.date)}): a new course, {why}")
                c = _course(file, c["n"] + 1, points, j, how, t, _line(t))
                runs.append(c)
        out.append(_point(c, p))
    return out, runs


def _point(c: dict, p: dict) -> dict:
    """One time point of course ``c``; updates the course's nadir and state."""
    seen = [_as(c["roles"], x) for x in p["lesions"]]
    here = {role: {x["id"]: x for x in seen if x["role"] == role}
            for role in ("target", "non-target")}  # a lesion is followed in its course role
    nadir = min(c["history"], key=lambda h: h[0]) if c["history"] else None
    targets, b_sum, base_missing = c["targets"], c["b_sum"], c["base_missing"]
    t = (_target(targets, here["target"], b_sum, base_missing, nadir, c["had_cr"]) if targets
         else None)
    nt = _non_target(c["others"], here["non-target"]) if c["others"] else None
    new = [x["id"] for x in seen if (x["role"] == "new" and _state(x) == "present")
           or (x["id"] in c["absent"] and _seen_again(x))]
    named = [f"{i[:40]} (absent at the course's baseline)" if i in c["absent"] else i[:40]
             for i in new]
    response, rule = _overall(t, nt, named, c["had_cr"])
    s = t["sum"] if t else None
    n_sum = nadir[0] if nadir else None
    complete = bool(t) and not t["missing"] and not base_missing
    base = c["base"]
    if complete:
        c["history"].append((s, p))
    c["had_cr"] = c["had_cr"] or response == CR  # the overall response, not the targets alone
    if response == PD and c["pd_date"] is None:
        c["pd_date"] = p["date"]
    return {
        "course": c["n"], "course_line": c["line"], "course_start": c["start"],
        "course_start_basis": c["start_basis"],
        "date": p["date"], "entry_ids": p["entry_ids"], "baseline_date": base["date"],
        "baseline_ids": base["entry_ids"], "baseline_basis": c["how"],
        "target_sum": None if s is None else float(s), "complete": complete,
        "missing": t["missing"] if t else [],
        "baseline_sum": float(b_sum) if targets and not base_missing else None,
        "nadir_sum": None if n_sum is None else float(n_sum),
        "nadir_date": nadir[1]["date"] if nadir else None,
        "nadir_ids": nadir[1]["entry_ids"] if nadir else (),
        "pct_baseline": _pct(s, b_sum) if complete else None,
        "pct_nadir": _pct(s, n_sum) if complete and nadir else None,
        "abs_nadir": float(s - n_sum) if complete and nadir else None,
        "target": t["response"] if t else None, "target_rule": t["rule"] if t else "",
        "non_target": nt["response"] if nt else None,
        "non_target_rule": nt["rule"] if nt else "",
        "new": bool(new), "new_ids": new, "response": response, "rule": rule}


def timepoints(file: PatientFile, *, baseline=None) -> list[dict]:
    """Each assessment after a baseline, every course in order: its ``course`` number and the
    baseline used, the sums, the changes, the target, non-target and overall responses and the
    rule that decided. ``baseline`` is the entry id of a scan to use as course 1's baseline
    instead of the rule."""
    return _run(file, baseline)[0]


def _target(targets: dict, here: dict, b_sum, base_missing: list, nadir, had_cr: bool) -> dict:
    """The target response at one scan (section 4.3.1, with 4.3.2 and 4.4.2)."""
    vals = {k: _value(here.get(k)) for k in targets}
    missing = [k for k, v in vals.items() if v is None]
    s = sum(v for v in vals.values() if v is not None)
    out = {"sum": s, "missing": missing}

    def say(response, rule):
        return {**out, "response": response, "rule": rule}

    if base_missing:
        return say(NE, f"the baseline lacks a measurement of target lesion(s) {_ids(base_missing)}"
                       ", so there is no baseline sum")
    back = [k for k, v in vals.items() if v and not targets[k]["node"]]
    if had_cr and back:
        return say(PD, f"target lesion(s) {_ids(back)} measured again after an overall complete "
                       "response: disease seen after a complete response is progression (Table "
                       "3, note a), for review")
    if nadir is not None:
        n = nadir[0]
        if 5 * (s - n) >= n and s - n >= 5:
            rise = f"{_pct(s, n)}%" if n else "from 0"
            rule = (f"target sum {_mm(s)} is {rise} and {_mm(s - n)} above the nadir of {_mm(n)} "
                    "(at least 20% and 5 mm)")
            if missing:
                rule += (f" without target lesion(s) {_ids(missing)}, whose measurements are "
                         "missing and could only add to it (section 4.4.2)")
            return say(PD, rule)
    if missing:
        return say(NE, f"target lesion(s) {_ids(missing)} not measured, and the measured ones do "
                       "not already show progression (section 4.4.2)")
    if all(v < NODE_NORMAL_MM if targets[k]["node"] else v == 0 for k, v in vals.items()):
        return say(CR, "every target lesion is gone and every target node is under 10 mm short "
                       f"axis (sum {_mm(s)})")
    if b_sum and 10 * (b_sum - s) >= 3 * b_sum:
        return say(PR, f"target sum {_mm(s)} is {-_pct(s, b_sum)}% below the baseline "
                       f"{_mm(b_sum)} (at least 30%)")
    vs_base = f"{_pct(s, b_sum):+}% from the baseline {_mm(b_sum)}" if b_sum else "no baseline sum"
    vs_nadir = f", {_mm(s - nadir[0])} from the nadir {_mm(nadir[0])}" if nadir else ""
    return say(SD, f"target sum {_mm(s)}: {vs_base}{vs_nadir}; neither a 30% fall nor a 20% and "
                   "5 mm rise")


def _non_target(others: dict, here: dict) -> dict:
    """The non-target response at one scan (section 4.3.3). Tumour markers, which a complete
    response also needs to be normal, are not read here."""
    worse, unseen, left = [], [], []
    for k, base in others.items():
        x = here.get(k)
        state = None if x is None else _state(x)
        if state in (None, "not evaluable"):
            unseen.append(k)
        elif state == "unequivocal progression":
            worse.append(k)
        elif not (state == "absent" or (base["node"] and x["mm"] is not None
                                        and x["mm"] < NODE_NORMAL_MM)):
            left.append(k)
    back = left  # a node in it is 10 mm or more, or present with no size: disease again
    if worse:
        return {"response": PD, "back": back, "rule": f"unequivocal progression of non-target "
                                                      f"lesion(s) {_ids(worse)}"}
    if unseen:
        return {"response": NE, "back": back,
                "rule": f"non-target lesion(s) {_ids(unseen)} not evaluated"}
    if left:
        return {"response": NON_CR_NON_PD, "back": back,
                "rule": f"non-target lesion(s) {_ids(left)} persist"}
    return {"response": CR, "back": [], "rule": "every non-target lesion is gone and every node "
                                                "under 10 mm (tumour markers, which the criteria "
                                                "also ask to be normal, are not read here)"}


def _overall(t, nt, new: list, had_cr: bool) -> tuple[str, str]:
    """The time-point response from Table 1 (target disease) or Table 2 (non-target only);
    after an overall complete response, a non-target seen again is progression. ``new`` holds
    the new lesions as they are named in the rule."""
    if new:
        return PD, f"new lesion(s) recorded: {', '.join(new)}"
    if t and t["response"] == PD:
        return PD, t["rule"]
    if nt and nt["response"] == PD:
        return PD, nt["rule"]
    if had_cr and nt and nt["back"]:
        return PD, (f"non-target lesion(s) {_ids(nt['back'])} present again after an overall "
                    "complete response: disease seen after a complete response is progression "
                    "(Table 3, note a), for review")
    if t is None:
        if nt is None:
            return NE, "no target or non-target lesion recorded at the baseline"
        return nt["response"], nt["rule"] + " (non-target disease only, Table 2)"
    also = f"; {nt['rule']}" if nt else ""
    if t["response"] == CR and nt and nt["response"] != CR:
        return PR, f"{t['rule']}; but {nt['rule']}: a partial response (Table 1)"
    return t["response"], t["rule"] + ("" if t["response"] == NE else also)


def best_overall(file: PatientFile, *, confirm: bool = True, min_stable_days=MIN_STABLE_DAYS,
                 course: int = 1) -> dict:
    """The best overall response of one course (1 is the first line assessed), with and without
    confirmation (section 4.4.3, Table 3); ``response`` is the one ``confirm`` selects. Time
    points after the course's first progression are not counted. ``min_stable_days`` is the
    protocol's minimum for stable disease, counted from the course's treatment start (else its
    baseline scan); its default is a placeholder."""
    if not (finite(min_stable_days) and min_stable_days >= 0):
        min_stable_days = MIN_STABLE_DAYS  # a bad value from a form: the default
    tps = [p for p in timepoints(file) if p["course"] == course]
    base = {"course": course, "confirm": confirm, "min_stable_days": min_stable_days,
            "confirm_days": CONFIRM_DAYS, "entry_ids": ()}
    if not tps:
        why = ("no lesion measurements" if not assessments(file) else
               _not_covered(file) if not applies(file) else
               "no assessment after the baseline" if course == 1 else
               f"no assessment after course {course}'s baseline"
               if any(c["course"] == course for c in courses(file)) else f"no course {course}")
        none = {"response": None, "rule": why}
        return {**base, **none, "confirmed": none, "unconfirmed": none, "start_date": None,
                "start_basis": "", "course_line": None}
    start = tps[0]["course_start"]
    first_pd = next((k for k, p in enumerate(tps) if p["response"] == PD), len(tps) - 1)
    tps = tps[:first_pd + 1]
    stable = NON_CR_NON_PD if tps[0]["target"] is None else SD
    met = next((p for p in tps if p["response"] not in (PD, NE)
                and _days(start, p["date"]) >= min_stable_days), None)
    fallback = _fallback(file, tps, met, stable, min_stable_days)
    # the fallback comes last, so on a tie the rule of the response's own row is the one shown
    unconfirmed = max([{"response": p["response"], "rule": (
        f"{NAMES[p['response']]} on {show_date(file, p['date'])}; no confirmation asked")}
        for p in tps if p["response"] in (CR, PR)] + [fallback], key=lambda c: RANK[c["response"]])
    confirmed = max([_table3(file, tps, k, met, stable)
                     for k, p in enumerate(tps) if p["response"] in (CR, PR)] + [fallback],
                    key=lambda c: RANK[c["response"]])
    pick = confirmed if confirm else unconfirmed
    ids = tuple(dict.fromkeys(i for p in tps for i in p["baseline_ids"] + p["entry_ids"]))
    return {**base, **pick, "confirmed": confirmed, "unconfirmed": unconfirmed,
            "start_date": start, "start_basis": tps[0]["course_start_basis"],
            "course_line": tps[0]["course_line"], "entry_ids": ids}


def _fallback(file, tps: list, met, stable: str, min_days) -> dict:
    """Best response without a (confirmed) CR or PR: stable disease once the minimum is met,
    else progression, else not evaluable (section 4.4.3)."""
    if met is not None:
        return {"response": stable, "rule": f"{NAMES[stable]} criteria met on "
                                            f"{show_date(file, met['date'])}, at least "
                                            f"{min_days:g} days from the start"}
    pd = next((p for p in tps if p["response"] == PD), None)
    if pd is not None:
        return {"response": PD, "rule": f"no stable disease at least {min_days:g} days from the "
                                        "start before progression on "
                                        f"{show_date(file, pd['date'])}"}
    return {"response": NE, "rule": f"no response, no progression, and no stable disease at "
                                    f"least {min_days:g} days from the start"}


def _table3(file, tps: list, k: int, met, stable: str) -> dict:
    """The row of Table 3 for the CR or PR at ``tps[k]`` and the time point after it. Time points
    not evaluable are passed over (PR, NE, PR counts as confirmed, section 4.4.4); one that
    meets the criteria fewer than ``CONFIRM_DAYS`` later is passed over too."""
    first = tps[k]
    x, when = first["response"], show_date(file, first["date"])
    keeps = (CR,) if x == CR else (CR, PR)
    nxt = None
    for p in tps[k + 1:]:
        if p["response"] == NE:
            continue
        if p["response"] in keeps and _days(first["date"], p["date"]) < CONFIRM_DAYS:
            continue
        nxt = p
        break
    y = nxt["response"] if nxt else NE
    then = (f"{NAMES[y]} on {show_date(file, nxt['date'])}" if nxt else
            "no later evaluable time point")
    if y in keeps:
        days = _days(first["date"], nxt["date"])
        return {"response": x, "rule": f"{NAMES[x]} on {when} confirmed by {then}, {days} days "
                                       f"later (at least {CONFIRM_DAYS})"}
    if x == PR and y == SD:
        return {"response": SD, "rule": f"partial response on {when} followed by {then}: stable "
                                        "disease, as Table 3's row reads (it attaches no minimum "
                                        "duration to this row)"}
    note = (" (Table 3, note a: disease seen after a complete response is progression); PR if "
            "the first CR is revised (Table 3, note a), for review") if (
        x == CR and y == PR) else " (Table 3)"
    if met is not None:
        return {"response": stable, "rule": f"{NAMES[x]} on {when} not confirmed: {then}; "
                                            f"{NAMES[stable]} met the minimum duration{note}"}
    worst = NE if y == NE else PD
    return {"response": worst, "rule": f"{NAMES[x]} on {when} not confirmed: {then}, and "
                                       f"{NAMES[stable]} did not meet the minimum duration{note}"}


def courses(file: PatientFile) -> list[dict]:
    """Each course: its number, line (when stated), baseline and how it was chosen, and start."""
    return [{"course": c["n"], "line": c["line"], "baseline_date": c["base"]["date"],
             "baseline_ids": c["base"]["entry_ids"], "baseline_basis": c["how"],
             "start_date": c["start"], "start_basis": c["start_basis"]} for c in _run(file)[1]]


def _baseline_checks(file, c: dict) -> list[str]:
    base, out = c["base"], []
    when = show_date(file, base["date"])
    targets = [x for x in base["lesions"] if x["role"] == "target" and x["id"] in c["roles"]]
    if len(targets) > MAX_TARGETS:
        out.append(f"{len(targets)} target lesions at the baseline of {when}; the criteria take "
                   f"at most {MAX_TARGETS} (section 4.2)")
    sites: dict = {}
    for x in targets:
        sites.setdefault(x["site"].lower(), []).append(x["id"])
    for site, ids in sites.items():
        if site and len(ids) > MAX_PER_ORGAN:
            out.append(f"{len(ids)} target lesions in {site[:40]} at the baseline of {when} "
                       f"({_ids(ids)}); the criteria take at most {MAX_PER_ORGAN} per organ "
                       "(section 4.2)")
    if sites.get(""):
        out.append(f"target lesion(s) {_ids(sites[''])} have no site, so the limit per organ "
                   "cannot be checked")
    for x in targets:
        v = _value(x)
        if v is None:
            out.append(f"target lesion {x['id'][:40]} has no measurement at the baseline of "
                       f"{when}")
        elif x["node"] and v < NODE_TARGET_MM:
            out.append(f"target node {x['id'][:40]} is {_mm(v)} short axis at the baseline of "
                       f"{when}, under the {NODE_TARGET_MM} mm a target node needs (sections "
                       "3.1.1, 4.2)")
        elif not x["node"] and v < MEASURABLE_MM:
            out.append(f"target lesion {x['id'][:40]} is {_mm(v)} at the baseline of {when}, "
                       f"under the {MEASURABLE_MM} mm measurable size on CT (section 3.1.1; the "
                       "record does not give the slice thickness, and a thicker slice raises "
                       "the minimum)")
    for x in base["lesions"]:
        if x["role"] == "non-target" and x["node"] and x["mm"] is not None and (
                x["mm"] < NODE_NORMAL_MM):
            out.append(f"non-target node {x['id'][:40]} is {_mm(x['mm'])} short axis at the "
                       f"baseline of {when}: a normal node, which the criteria do not record "
                       "(section 4.2)")
        if x["id"] in c["absent"]:
            out.append(f"lesion {x['id'][:40]} is recorded absent at the baseline of {when}: it "
                       "is not baseline disease of this course, and if a later scan of the course "
                       "records it again it counts as a new lesion")
        elif x["role"] == "new":
            out.append(f"lesion {x['id'][:40]} is recorded as new at the baseline of {when}; it is "
                       "baseline disease, followed as a non-target in this course")
    if c["started"] is not None:
        gap = _days(base["date"], c["start"])
        if gap > BASELINE_MAX_DAYS:
            out.append(f"the baseline scan of {when} is {gap} days before {c['start_basis']}; "
                       "the criteria ask for no more than 4 weeks (section 3.2.1)")
    return out


def checks(file: PatientFile) -> list[str]:
    """Where the record departs from what the criteria ask. The engine reports; it never picks
    lesions."""
    if not applies(file):
        return [_not_covered(file)]
    tps, runs = _run(file)
    out = [line for c in runs for line in _baseline_checks(file, c)]
    treatments = by_date(e for e in file.active if e.kind == "treatment" and e.date)
    if runs and treatments and runs[0]["base"]["date"] > treatments[0].date:
        out.append(f"no scan is on or before the first treatment's start "
                   f"({show_date(file, treatments[0].date)}), so the baseline of "
                   f"{show_date(file, runs[0]['base']['date'])} is a scan after treatment began "
                   "(section 3.2.1 asks for one within 4 weeks before it)")
    for p in assessments(file):
        d = show_date(file, p["date"])
        for x in p["repeated"]:
            out.append(f"lesion {x['id'][:40]} is given more than once on {d}; the first is used")
        for x in p["lesions"]:
            if _state(x) is None:
                out.append(f"lesion {x['id'][:40]} on {d}: the state {x['state'][:40]!r} is not "
                           f"one for a {x['role']} lesion ({', '.join(ROLE_STATES[x['role']])}), "
                           "so the lesion is read as not evaluable")
    scans = {p["date"]: p for p in assessments(file)}
    course_roles = {c["n"]: c["roles"] for c in runs}
    absent_of = {c["n"]: c["absent"] for c in runs}
    for t in tps:
        roles = course_roles[t["course"]]
        for x in scans[t["date"]]["lesions"]:
            d, was = show_date(file, t["date"]), roles.get(x["id"])
            if x["role"] == "new" and was is not None:
                out.append(f"lesion {x['id'][:40]} on {d} is recorded as new but is at its "
                           f"course's baseline; it is followed as a {was} in this course, not "
                           "counted as a new lesion")
            elif x["role"] in ("target", "non-target") and was != x["role"] and (
                    x["id"] not in absent_of[t["course"]]):
                out.append(f"lesion {x['id'][:40]} on {d} is recorded as {x['role']} but is not "
                           "one at its course's baseline; lesions are chosen at the baseline, "
                           "so it is not counted")
    return list(dict.fromkeys(out))


def spider(file: PatientFile) -> list[dict]:
    """Percent change of the target sum from each course's baseline over time, each course from
    its baseline (0) on; time points with a missing target lesion are left out."""
    out: list = []
    for p in timepoints(file):
        if p["pct_baseline"] is None:
            continue
        b = p["baseline_date"]
        if not out or out[-1]["course"] != p["course"]:
            out.append({"course": p["course"], "date": b, "day": 0, "pct": 0.0,
                        "response": "baseline"})
        out.append({"course": p["course"], "date": p["date"], "day": _days(b, p["date"]),
                    "pct": p["pct_baseline"], "response": p["response"]})
    return out


def waterfall(files, *, course: int = 1) -> list[dict]:
    """Each file's best (lowest) percent change from the baseline of one course (the first
    unless told) and that course's best overall response, highest change first; files without a
    complete time point in that course are left out. Points after the course's first
    progression are not counted, as in ``best_overall``."""
    out = []
    for f in files:
        mine = [p for p in timepoints(f) if p["course"] == course]
        first_pd = next((k for k, p in enumerate(mine) if p["response"] == PD), len(mine))
        changes = [p["pct_baseline"] for p in mine[:first_pd + 1]  # as best_overall counts them
                   if p["pct_baseline"] is not None]
        if changes:
            out.append({"file_id": f.id, "title": f.title, "kind": f.kind, "course": course,
                        "best_pct": min(changes),
                        "response": best_overall(f, course=course)["response"]})
    return sorted(out, key=lambda r: -r["best_pct"])


def _text(file, p: dict) -> str:
    course = f" (course {p['course']})" if p["course"] > 1 else ""
    return (f"Time point {show_date(file, p['date'])}{course}: {NAMES[p['response']]}, {BASIS}: "
            f"{p['rule']}.")


def findings(file: PatientFile) -> list[Finding]:
    tps = timepoints(file)
    out = [Finding(f"response:{p['date']}", _text(file, p), OBSERVED, "response",
                   tuple(dict.fromkeys(p["entry_ids"] + p["baseline_ids"] + p["nadir_ids"])),
                   {"value": p["response"], "pct_baseline": p["pct_baseline"],
                    "course": p["course"], "source": SOURCE.cite})
           for p in tps]
    for n in dict.fromkeys(p["course"] for p in tps):
        best = best_overall(file, course=n)
        line = f", line {best['course_line']}" if best["course_line"] else ""
        out.append(Finding(f"response:best:{n}", f"Best overall response with confirmation, "
                           f"course {n}{line}: {NAMES[best['response']]}, {BASIS}: "
                           f"{best['rule']}.", OBSERVED, "response", best["entry_ids"],
                           {"value": best["response"], "course": n, "source": SOURCE.cite}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    """An alert when the latest time point is progressive disease."""
    tps = timepoints(file)
    if not tps or tps[-1]["response"] != PD:
        return []
    p = tps[-1]
    if p["missing"]:
        trust, why = "moderate", (f"target lesion(s) {_ids(p['missing'])} were not measured at "
                                  f"this scan; the call rests on what was measured ({BASIS})")
    else:
        trust, why = "strong", f"the published arithmetic on the recorded measurements ({BASIS})"
    return [Alert(_text(file, p), OBSERVED, p["rule"], SOURCE, p["date"], trust, why, 3,
                  ("response", p["entry_ids"][-1]), "response:progression")]


def summary(file: PatientFile) -> dict:
    points = assessments(file)
    if not points:
        return {"headline": "No lesion measurements", "lines": [], "count": 0}
    tps = timepoints(file)
    latest = (f"latest time point: {NAMES[tps[-1]['response']]}" if tps else
              "no time point after the baseline")
    lines = [f.text for f in findings(file)] + [f"Check: {c}" for c in checks(file)]
    return {"headline": f"{count(len(points), 'scan', 'scans')} with lesions, {latest} ({BASIS})",
            "lines": lines, "count": len(points)}


def methods() -> list[dict]:
    solid = "solid tumours (not lymphoma)"
    rows = [
        ("target sum: longest diameters, short axis for nodes; a lesion too small to measure "
         f"counts {TOO_SMALL_MM} mm, one gone counts 0 (sections 4.2, 4.3.2)", SOURCE),
        ("complete response: every target gone, every node under 10 mm; partial: a fall of at "
         "least 30% from the baseline sum; progression: a rise of at least 20% and 5 mm over the "
         "nadir (the smallest earlier sum, the baseline included) or a new lesion (4.3.1)", SOURCE),
        ("a missing target measurement makes the time point not evaluable unless the measured "
         "lesions already show progression (4.4.2)", SOURCE),
        ("non-target: complete response, non-CR/non-PD, unequivocal progression; time point by "
         "Tables 1 and 2", SOURCE),
        ("best overall response without confirmation: the best time point; stable disease "
         f"counts only {MIN_STABLE_DAYS} days or more from the start", MIN_STABLE_SOURCE),
        (f"best overall response with confirmation: Table 3, confirmed {CONFIRM_DAYS} days or "
         "more later", CONFIRM_SOURCE),
        ("courses: each line of treatment against its own baseline, as trials assess a line; "
         "the baseline is the last scan on or before the line's start (the first: else the "
         "first scan)", BASELINE_SOURCE),
        ("checks: at most 5 targets and 2 per organ, 10 mm measurable, 15 mm for a target node, "
         "baseline within 4 weeks of the start (3.1.1, 3.2.1, 4.2)", SOURCE)]
    return [{"rule": r, "source": s, "status": IMPLEMENTED, "applies_to": solid} for r, s in rows]


WORKBENCH = register(Workbench(
    key="response", title="Response", kinds=(), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.response:render"))
