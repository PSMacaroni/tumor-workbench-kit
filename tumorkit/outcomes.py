"""Outcomes (docs/outcomes.md): each file's endpoints from what its record states, and across a
set of files the Kaplan-Meier curve, the log-rank test and the restricted mean survival time, in
the standard library alone.

These describe a set of records, never one patient's outlook. Endpoints are recorded facts
(observed); the estimates across files are model inferences with their 95% intervals. A grouping
known only after time zero (a response, a later treatment) is refused unless a landmark is given:
compared from time zero, it credits one group with the time it had to survive to join it
(immortal time bias). Synthetic files are never mixed with public or local files in one curve.
"""

from __future__ import annotations

import math
from bisect import bisect_left
from collections import Counter
from dataclasses import replace
from datetime import date, timedelta

from tumorkit.model import (
    EVENT_TYPES,
    GUIDELINE,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    PLANNED,
    REFERENCE_KINDS,
    PatientFile,
    Source,
    by_date,
    count,
    is_date,
    show_date,
)

ORIGINS = ("diagnosis", "treatment")
ENDPOINTS = ("os", "pfs")
NAMES = {"os": "overall survival", "pfs": "progression-free survival"}
NOT_REACHED = "not reached"
Z = 1.959963984540054   # the standard normal's 97.5th percentile: a two-sided 95% interval
HALF = 0.5 + 1e-9       # S(t) at most one half, allowing for rounding in the product
MIN_GROUP = 10
SMALL_GROUP = Source(PLACEHOLDER, "a warning under 10 patients in a group: a display rule of this "
                                  "kit, not taken from a source")
SOURCES = {
    "endpoints": Source(GUIDELINE, "FDA. Clinical Trial Endpoints for the Approval of Cancer Drugs "
                                   "and Biologics: Guidance for Industry, December 2018 (OS: death "
                                   "from any cause, censored at the last date known alive; PFS: "
                                   "progression or death, censored at the last assessment)"),
    "kaplan-meier": Source(LITERATURE, "Kaplan EL, Meier P. Nonparametric estimation from "
                                       "incomplete observations. J Am Stat Assoc 1958;53:457-481"),
    "greenwood": Source(LITERATURE, "Greenwood M. The natural duration of cancer. Reports on "
                                    "Public Health and Medical Subjects 33. London: HMSO, 1926"),
    "log-log interval": Source(LITERATURE, "Kalbfleisch JD, Prentice RL. The Statistical Analysis "
                                           "of Failure Time Data, 2nd ed. Wiley, 2002 (the "
                                           "log(-log) transform)"),
    "median interval": Source(LITERATURE, "Brookmeyer R, Crowley J. A confidence interval for the "
                                          "median survival time. Biometrics 1982;38:29-41"),
    "log-rank": Source(LITERATURE, "Mantel N. Evaluation of survival data and two new rank order "
                                   "statistics arising in its consideration. Cancer Chemother Rep "
                                   "1966;50:163-170; Peto R, Peto J. Asymptotically efficient rank "
                                   "invariant test procedures. J R Stat Soc A 1972;135:185-207"),
    "rmst": Source(LITERATURE, "Royston P, Parmar MKB. BMC Med Res Methodol 2013;13:152; "
                               "variance: Klein JP, Moeschberger ML. Survival Analysis, 2nd ed. "
                               "Springer, 2003"),
    "landmark": Source(LITERATURE, "Anderson JR, Cain KC, Gelber RD. Analysis of survival by "
                                   "tumor response. J Clin Oncol 1983;1:710-719; Suissa S. "
                                   "Immortal time bias in pharmaco-epidemiology. Am J Epidemiol "
                                   "2008;167:492-499"),
}
GUARD = ("This grouping is known only after time zero (a response, a later treatment). Compared "
         "from time zero, one group gets the event-free time it had to survive to join it "
         "(immortal time bias, Suissa 2008). Give a landmark in days after the origin: patients "
         "still followed then are grouped by what is known then, and time starts there "
         "(Anderson, Cain and Gelber 1983).")
PROFILE_AFTER = ("A profile field holds what the file says today and has no date in the "
                 "patient's course, so it cannot show what was known at a landmark. A grouping "
                 "known only after the origin needs a function of the file, which is given the "
                 "file as it stood at the landmark.")
DESCRIBES = "a description of these records, not a prediction for any patient"


# ---------------------------------------------------------------------------- one file

def _type(e) -> str | None:
    t = e.details.get("type") if isinstance(e.details, dict) else None
    return t if isinstance(t, str) else None


def _days(start: str, end: str) -> int:
    return (date.fromisoformat(end) - date.fromisoformat(start)).days


def endpoints(file: PatientFile, *, origin: str = "diagnosis") -> dict:
    """The file's origin, death, progression and last contact, and its ``os`` and ``pfs``, each
    {days, event, censored_at, entry_ids, how}; or {file, reason} when there is no usable
    origin. Planned entries and reference material are not part of the course and are skipped.
    An endpoint the record cannot decide is {reason} instead of numbers: an undated or a
    conflicting death (both endpoints), an undated progression, one dated after the death or
    one on or before a diagnosis origin (``pfs``). A progression on or before a treatment start
    came before it: it is not counted and ``pfs.how`` names it.

    Origin: the earliest event of type diagnosis (``origin="diagnosis"``) or the first
    treatment's start (``origin="treatment"``), else the earliest dated entry. Death: the event
    of type death. Progression: the earliest event of type progression or recurrence after the
    origin. Last contact: the latest date an entry records (its date, or a treatment's end
    date), the last event of type last contact when one is the latest; never after the death."""
    if origin not in ORIGINS:
        return {"file": file.id, "reason": f"origin {str(origin)[:40]!r} is not one of "
                                           f"{', '.join(ORIGINS)}"}
    course = [e for e in by_date(file.active)
              if e.kind not in REFERENCE_KINDS and e.status != PLANNED]
    dated = [e for e in course if is_date(e.date)]
    if not dated:
        return {"file": file.id, "reason": "no dated entry to count time from"}
    typed = {t: [e for e in course if e.kind == "event" and _type(e) == t] for t in EVENT_TYPES}

    def when(d: str) -> str:
        return show_date(file, d)

    def pick(e) -> dict | None:
        return None if e is None else {"date": e.date, "entry_id": e.id}

    def seen(e) -> str:
        """The latest date an entry shows the patient alive: a treatment's end date counts."""
        return max(e.date, e.end_date) if is_date(e.end_date) else e.date

    if origin == "diagnosis":
        found = [e for e in typed["diagnosis"] if is_date(e.date)]
        what, missing = "the diagnosis event", "no dated diagnosis event"
        if len(found) > 1:
            what = f"the earliest of {len(found)} diagnosis events"
    else:
        found = [e for e in dated if e.kind == "treatment"]
        what, missing = "the start of the first treatment", "no treatment"
    start = found[0] if found else dated[0]
    start_how = what if found else f"the earliest dated entry ({missing} is recorded)"

    os_reason = pfs_reason = None
    deaths = typed["death"]
    undated = next((e for e in deaths if not is_date(e.date)), None)
    death_dates = sorted({e.date for e in deaths if is_date(e.date)})
    if undated is not None:
        os_reason = f"the death event {undated.id} has no date"
    elif len(death_dates) > 1:
        os_reason = (f"{len(deaths)} death events give different dates "
                     f"({', '.join(when(d) for d in death_dates)})")
    death = deaths[0] if deaths and os_reason is None else None
    if death is not None and death.date < start.date:
        return {"file": file.id, "reason": f"the death ({when(death.date)}) is dated before the "
                                           f"origin ({when(start.date)})"}
    progressions = [e for e in course if e.kind == "event"
                    and _type(e) in ("progression", "recurrence")]
    undated = next((e for e in progressions if not is_date(e.date)), None)
    late = next((e for e in progressions if death is not None and is_date(e.date)
                 and e.date > death.date), None)
    if os_reason is not None:
        pfs_reason = os_reason
    elif undated is not None:
        pfs_reason = f"the {_type(undated)} event {undated.id} has no date"
    elif late is not None:
        pfs_reason = (f"the {_type(late)} of {when(late.date)} is dated after the death of "
                      f"{when(death.date)}")
    progression = next((e for e in progressions if is_date(e.date) and e.date > start.date),
                       None)
    early = [e for e in progressions if is_date(e.date) and e.date <= start.date]
    early_note = ""
    if early and origin == "diagnosis" and found:
        if pfs_reason is None:  # a progression before the disease is diagnosed contradicts it
            pfs_reason = (f"the {_type(early[0])} of {when(early[0].date)} is dated on or "
                          f"before the diagnosis of {when(start.date)}")
    elif len(early) == 1:  # it belongs to what came before the start
        early_note = (f"; a {_type(early[0])} recorded on {when(early[0].date)}, on or before "
                      "the start, is not counted")
    elif early:
        early_note = (f"; {len(early)} progressions or recurrences recorded on or before the "
                      f"start (the latest on {when(early[-1].date)}) are not counted")

    last_date = max(seen(e) for e in dated)
    at_last = [e for e in dated if seen(e) == last_date]
    last = next((e for e in reversed(at_last) if e.kind == "event"
                 and _type(e) == "last contact"), at_last[-1])
    recorded = [e for e in typed["last contact"] if is_date(e.date)]
    if _type(last) == "last contact" and last.kind == "event":
        last_how = "the last contact event"
    elif recorded:
        last_how = (f"the latest dated entry, later than the recorded last contact of "
                    f"{when(recorded[-1].date)}")
    else:
        last_how = "the latest dated entry (no last contact event is recorded)"
    if last_date != last.date:
        last_how += ", by the end date it records"
    if death is not None and last_date > death.date:
        later = sum(seen(e) > death.date for e in dated)
        last, last_date = death, death.date
        last_how = (f"the death; {count(later, 'entry records', 'entries record')} a later "
                    "date")

    if os_reason is not None:
        os_ = {"reason": os_reason}
    elif death is not None:
        os_ = {"days": _days(start.date, death.date), "event": True, "censored_at": None,
               "entry_ids": [start.id, death.id], "how": f"from the origin to the recorded death "
                                                        f"of {when(death.date)}"}
    else:
        os_ = {"days": _days(start.date, last_date), "event": False, "censored_at": last_date,
               "entry_ids": [start.id, last.id],
               "how": f"no death is recorded: censored at the last contact, {when(last_date)}, "
                      "the latest date the record shows the patient alive"}
    first = min((e for e in (progression, death) if e is not None), key=lambda e: e.date,
                default=None)
    scans = [e for e in dated if e.kind == "imaging" and start.date < e.date <= last_date]
    if pfs_reason is not None:
        pfs = {"reason": pfs_reason}
    elif first is not None:
        what = "death" if first is death else _type(first)
        pfs = {"days": _days(start.date, first.date), "event": True, "censored_at": None,
               "entry_ids": [start.id, first.id],
               "how": f"from the origin to the recorded {what} of {when(first.date)}, the first "
                      "of progression, recurrence or death"}
    elif scans:
        pfs = {"days": _days(start.date, scans[-1].date), "event": False,
               "censored_at": scans[-1].date, "entry_ids": [start.id, scans[-1].id],
               "how": f"no progression or death is recorded: censored at the last scan, "
                      f"{when(scans[-1].date)}, the last disease assessment in the record"}
    else:
        pfs = {"days": _days(start.date, last_date), "event": False, "censored_at": last_date,
               "entry_ids": [start.id, last.id],
               "how": f"no progression or death is recorded and no scan after the origin: "
                      f"censored at the last contact, {when(last_date)}; with no assessment "
                      "then, a progression may have gone unrecorded"}
    if "how" in pfs:
        pfs["how"] += early_note
    return {
        "file": file.id, "kind": file.kind,
        "origin": {"date": start.date, "entry_id": start.id, "how": start_how,
                   "fallback": not found},
        "death": pick(death), "progression": pick(progression),
        "last_contact": {"date": last_date, "entry_id": last.id, "how": last_how},
        "os": os_, "pfs": pfs, "evidence": OBSERVED, "source": SOURCES["endpoints"],
        "text": f"Days from {start_how}, as the record states them. Censoring: overall "
                "survival at the last date the record shows the patient alive; progression-"
                "free survival at the last scan, else the last contact. A description of this "
                "record, not a prognosis."}


# ---------------------------------------------------------------------- across files

def _time_ok(t) -> bool:
    """A finite number of 0 or more, not a bool."""
    if isinstance(t, bool) or not isinstance(t, (int, float)):
        return False
    try:
        return math.isfinite(t) and t >= 0
    except OverflowError:  # an int too large for a float
        return False


def _pairs(times, events) -> tuple[list, str | None]:
    """(time, event) sorted by time, or a reason the input is refused."""
    if not isinstance(times, (list, tuple)) or not isinstance(events, (list, tuple)):
        return [], "times and events are lists"
    if len(times) != len(events):
        return [], f"{len(times)} times and {len(events)} event flags: one flag per time"
    out = []
    for i, (t, e) in enumerate(zip(times, events, strict=True), start=1):
        if not _time_ok(t):
            return [], f"time {i} ({str(t)[:40]!r}) is not a finite number of 0 or more"
        if not (isinstance(e, bool) or (isinstance(e, int) and e in (0, 1))):
            return [], f"event {i} ({str(e)[:40]!r}) is not true or false"
        out.append((float(t), bool(e)))
    return sorted(out), None


def _row(t: float, at_risk: int, events: int, censored_at: list, s: float, gw: float) -> dict:
    """One step: Greenwood's standard error and the log(-log) 95% interval (undefined at S = 0,
    one before the first event)."""
    if s == 0:
        se = lower = upper = None
    elif gw == 0:
        se, lower, upper = 0.0, s, s
    else:
        se = s * math.sqrt(gw)
        spread = Z * math.sqrt(gw) / abs(math.log(s))
        lower, upper = s ** math.exp(spread), s ** math.exp(-spread)
    return {"time": t, "at_risk": at_risk, "events": events, "censored": len(censored_at),
            "censored_at": censored_at, "survival": s, "std_err": se, "lower": lower,
            "upper": upper}


def kaplan_meier(times, events) -> list[dict]:
    """The product-limit curve: one row per event time with ``at_risk`` (followed to at least
    that time), ``events``, ``censored`` and ``censored_at`` (since the previous row: after its
    events, before this time), ``survival``, ``std_err`` (Greenwood) and ``lower``/``upper``
    (95%, log(-log)). At a tie, events come before censorings. When follow-up runs past the last
    event, one more row at the longest follow-up has no events. After the last row, its
    ``at_risk`` minus its ``events`` are censored at its time. Empty input is an empty curve; a
    time that is not a finite number of 0 or more, or a flag that is not true or false, raises
    ValueError (``compare`` and ``logrank`` say why instead)."""
    pairs, problem = _pairs(times, events)
    if problem:
        raise ValueError(problem)
    rows, pending = [], []
    at_risk, s, gw, i = len(pairs), 1.0, 0.0, 0
    while i < len(pairs):
        t, j = pairs[i][0], i
        while j < len(pairs) and pairs[j][0] == t:
            j += 1
        d = sum(e for _, e in pairs[i:j])
        if d:
            s *= 1 - d / at_risk
            gw = gw + d / (at_risk * (at_risk - d)) if at_risk > d else gw
            rows.append(_row(t, at_risk, d, pending, s, gw))
            pending = []
        pending.extend([t] * (j - i - d))
        at_risk -= j - i
        i = j
    if pairs and (not rows or pairs[-1][0] > rows[-1]["time"]):
        end = pairs[-1][0]
        rows.append(_row(end, pending.count(end), 0, [x for x in pending if x < end], s, gw))
    return rows


def median(curve) -> dict:
    """The median (the first time S(t) is at most one half) and its 95% interval (Brookmeyer and
    Crowley: the times whose log(-log) interval holds one half, as R's survival package reads
    it); each is a time or ``NOT_REACHED``."""
    if not curve:
        return {"reason": "no patients"}

    def first(key):
        for r in curve:
            value = r["survival"] if r[key] is None else r[key]
            if value <= HALF:
                return r["time"]
        return NOT_REACHED

    return {"median": first("survival"), "lower": first("lower"), "upper": first("upper"),
            "source": SOURCES["median interval"]}


def at(curve, t) -> dict:
    """S(t) with its standard error and interval; a reason after the longest follow-up."""
    if not _time_ok(t):
        return {"reason": f"{str(t)[:40]!r} is not a finite number of 0 or more"}
    if not curve:
        return {"time": t, "reason": "no patients"}
    if t > curve[-1]["time"] and curve[-1]["survival"] > 0:
        return {"time": t, "reason": f"after the longest follow-up ({curve[-1]['time']:g}): the "
                                     "curve is not known that far"}
    row = next((r for r in reversed(curve) if r["time"] <= t), None)
    if row is None:
        return {"time": t, "survival": 1.0, "std_err": 0.0, "lower": 1.0, "upper": 1.0}
    return {"time": t, **{k: row[k] for k in ("survival", "std_err", "lower", "upper")}}


def risk_table(curve, at_times) -> list[dict]:
    """For each time: ``at_risk`` (followed to at least that time) and ``events`` (up to and
    including it). A time that is not a finite number of 0 or more gets a ``reason``."""
    out = []
    for t in at_times if isinstance(at_times, (list, tuple)) else []:
        if not _time_ok(t):
            out.append({"time": str(t)[:40], "reason": "not a finite number of 0 or more"})
            continue
        after = next((r for r in curve if r["time"] >= t), None)
        n = 0 if after is None else after["at_risk"] + sum(c >= t for c in after["censored_at"])
        out.append({"time": t, "at_risk": n,
                    "events": sum(r["events"] for r in curve if r["time"] <= t)})
    return out


def rmst(curve, tau) -> dict:
    """The area under the curve from 0 to ``tau`` (the restricted mean survival time), with its
    standard error (Klein and Moeschberger 2003: the sum over event times up to ``tau`` of
    A² d / (n (n - d)), A the area from that time to ``tau``). ``tau`` must not pass the longest
    follow-up, unless the curve has reached 0."""
    if not _time_ok(tau) or tau == 0:
        return {"reason": f"tau ({str(tau)[:40]!r}) is not a finite number above 0"}
    if not curve:
        return {"tau": tau, "reason": "no patients"}
    if tau > curve[-1]["time"] and curve[-1]["survival"] > 0:
        return {"tau": tau, "reason": f"tau is after the longest follow-up "
                                      f"({curve[-1]['time']:g}): the curve is not known that far"}
    steps = [r for r in curve if r["events"] and r["time"] < tau]
    starts = [0.0] + [r["time"] for r in steps]
    levels = [1.0] + [r["survival"] for r in steps]
    pieces = [lv * ((starts[k + 1] if k + 1 < len(starts) else tau) - starts[k])
              for k, lv in enumerate(levels)]
    after, var = 0.0, 0.0  # after: the area from a step's time to tau
    for k in range(len(steps), 0, -1):
        after += pieces[k]
        r = steps[k - 1]
        if r["at_risk"] > r["events"]:
            var += after * after * r["events"] / (r["at_risk"] * (r["at_risk"] - r["events"]))
    return {"tau": tau, "rmst": sum(pieces), "std_err": math.sqrt(var), "source": SOURCES["rmst"]}


def _chi2_tail(x: float, df: int) -> float:
    """P(chi-square with ``df`` degrees of freedom > ``x``): the regularized upper incomplete
    gamma Q(df/2, x/2), by its series below a + 1 and its continued fraction above (Press WH et
    al. Numerical Recipes, 3rd ed., 2007); erfc for one degree of freedom. NaN for NaN."""
    if math.isnan(x):
        return math.nan
    if x == math.inf:
        return 0.0
    if x <= 0:
        return 1.0
    if df == 1:
        return math.erfc(math.sqrt(x / 2))
    a, z = df / 2, x / 2
    front = math.exp(a * math.log(z) - z - math.lgamma(a))
    if z < a + 1:
        term = total = 1 / a
        for n in range(1, 10_000):
            term *= z / (a + n)
            total += term
            if abs(term) < abs(total) * 1e-16:
                break
        return max(0.0, 1 - front * total)
    tiny = 1e-300
    b = z + 1 - a
    c, d = 1 / tiny, 1 / b
    h = d
    for i in range(1, 10_000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        h *= d * c
        if abs(d * c - 1) < 1e-15:
            break
    return front * h


def _solve(m: list, v: list) -> list | None:
    """``m`` x = ``v`` by Gaussian elimination with partial pivoting; None when singular."""
    n = len(v)
    a = [row[:] + [v[i]] for i, row in enumerate(m)]
    scale = max((abs(x) for row in m for x in row), default=0.0) or 1.0
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(a[r][col]))
        if abs(a[pivot][col]) <= 1e-12 * scale:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        for r in range(col + 1, n):
            f = a[r][col] / a[col][col]
            for k in range(col, n + 1):
                a[r][k] -= f * a[col][k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        x[r] = (a[r][n] - sum(a[r][k] * x[k] for k in range(r + 1, n))) / a[r][r]
    return x


def logrank(groups) -> dict:
    """The log-rank test of two or more groups, ``groups`` = {name: (times, events)}: the
    statistic (O - E)' V⁻¹ (O - E) over all groups but the last, its degrees of freedom (groups
    minus one), the p-value of the chi-square tail and each group's observed and expected events.
    A reason instead when a group is empty, nobody has an event, a group has nobody at risk at
    any event time, or the input is refused."""
    if not isinstance(groups, dict) or len(groups) < 2:
        return {"reason": "the log-rank test needs two or more groups"}
    data = {}
    for name, value in groups.items():
        label = str(name)[:40]
        if not (isinstance(value, (list, tuple)) and len(value) == 2):
            return {"reason": f"group {label!r}: give (times, events)"}
        pairs, problem = _pairs(*value)
        if problem:
            return {"reason": f"group {label!r}: {problem}"}
        if not pairs:
            return {"reason": f"group {label!r} has no patients"}
        data[name] = pairs
    names, k = list(data), len(data)
    times = {g: [t for t, _ in data[g]] for g in names}  # sorted by _pairs
    deaths = {g: Counter(t for t, e in data[g] if e) for g in names}
    event_times = sorted(set().union(*deaths.values()))
    if not event_times:
        return {"reason": "no group has an event: there is nothing to compare"}
    expected, var = [0.0] * k, [[0.0] * k for _ in range(k)]
    ever = [False] * k
    for t in event_times:
        at_risk = [len(times[g]) - bisect_left(times[g], t) for g in names]
        n, d = sum(at_risk), sum(deaths[g][t] for g in names)
        for a in range(k):
            expected[a] += d * at_risk[a] / n
            ever[a] = ever[a] or at_risk[a] > 0
        if n > 1:
            f = d * (n - d) / (n * n * (n - 1))
            for a in range(k):
                for b in range(k):
                    var[a][b] += f * at_risk[a] * ((n if a == b else 0) - at_risk[b])
    if not all(ever):
        return {"reason": f"group {str(names[ever.index(False)])[:40]!r} has nobody at risk at "
                          "any event time"}
    observed = [sum(deaths[g].values()) for g in names]
    u = [observed[a] - expected[a] for a in range(k - 1)]
    x = _solve([row[:k - 1] for row in var[:k - 1]], u)
    if x is None:
        return {"reason": "the test's variance is zero: the groups cannot be told apart"}
    statistic = sum(ua * xa for ua, xa in zip(u, x, strict=True))
    return {"statistic": statistic, "df": k - 1, "p": _chi2_tail(statistic, k - 1),
            "groups": [{"group": g, "n": len(data[g]), "observed": observed[a],
                        "expected": expected[a]} for a, g in enumerate(names)],
            "source": SOURCES["log-rank"]}


def _label(value) -> str | None:
    """A group's name from a profile value or a grouping function's result."""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, str):
        return " ".join(value.split()) or None
    if isinstance(value, (int, float)) and _time_ok(abs(value)):
        return f"{value:g}"
    return None


def _up_to(file: PatientFile, origin: str, days: float) -> PatientFile:
    """A copy of the file holding only the entries dated up to ``days`` after ``origin``: what
    was known at the landmark (the profile has no date in the course and stays as it is). A
    treatment stopped after the landmark has no end date in the copy: it was still running."""
    cutoff = (date.fromisoformat(origin) + timedelta(days=math.floor(days))).isoformat()
    return replace(file, entries=tuple(
        replace(e, end_date=None) if is_date(e.end_date) and e.end_date > cutoff else e
        for e in file.entries if is_date(e.date) and e.date <= cutoff))


def compare(files, by, *, endpoint: str = "os", landmark_days=None,
            after_origin: bool = False) -> dict:
    """Each group's curve, median and size, and the log-rank test across the groups, for files
    grouped by ``by`` (a profile key, or a function of a file). A grouping flagged
    ``after_origin`` must be a function and needs ``landmark_days``; with a landmark, files whose
    event or censoring is on or before it are left out, time starts at it, and a function sees
    only the entries dated up to it. Files whose endpoint has a reason, and synthetic files when
    other files are present, are left out. Says how many files were left out and why, and when
    every file is synthetic."""
    if endpoint not in ENDPOINTS:
        return {"reason": f"endpoint {str(endpoint)[:40]!r} is not one of {', '.join(ENDPOINTS)}"}
    if isinstance(by, str):
        label, group_of = f"profile {by[:40]}", lambda f: f.profile.get(by)
    elif callable(by):
        label, group_of = str(getattr(by, "__name__", "a function"))[:40], by
    else:
        return {"reason": "by: a profile key or a function of a file"}
    if landmark_days is not None and not (_time_ok(landmark_days) and landmark_days > 0):
        return {"reason": f"the landmark ({str(landmark_days)[:40]!r}) is not a finite number of "
                          "days above 0"}
    if after_origin and not callable(by):
        return {"reason": PROFILE_AFTER, "source": SOURCES["landmark"]}
    if after_origin and landmark_days is None:
        return {"reason": GUARD, "source": SOURCES["landmark"]}
    files = list(files)
    kinds = {f.kind == "synthetic" for f in files}
    mixed, synthetic = len(kinds) == 2, kinds == {True}
    left_out, points, fallback = [], {}, 0
    for f in files:
        if mixed and f.kind == "synthetic":
            left_out.append({"file": f.id, "reason": "synthetic: never mixed with public or "
                                                     "local files in one curve"})
            continue
        ep = endpoints(f)
        if "reason" in ep:
            left_out.append({"file": f.id, "reason": ep["reason"]})
            continue
        if "reason" in ep[endpoint]:
            left_out.append({"file": f.id, "reason": f"{NAMES[endpoint]}: "
                                                     f"{ep[endpoint]['reason']}"})
            continue
        days, event = ep[endpoint]["days"], ep[endpoint]["event"]
        seen = f
        if landmark_days is not None:
            if days <= landmark_days:
                left_out.append({"file": f.id, "reason": f"its {'event' if event else 'censoring'}"
                                                         f" is on or before the landmark (day "
                                                         f"{landmark_days:g})"})
                continue
            days -= landmark_days
            if callable(by):
                seen = _up_to(f, ep["origin"]["date"], landmark_days)
        try:
            name = _label(group_of(seen))
        except Exception as err:  # noqa: BLE001  one file the grouping cannot read stops no other
            left_out.append({"file": f.id, "reason": f"the grouping cannot read it "
                                                     f"({type(err).__name__})"})
            continue
        if name is None:
            left_out.append({"file": f.id, "reason": f"no text, number or yes/no for {label}"})
            continue
        fallback += ep["origin"]["fallback"]
        points.setdefault(name, []).append((days, event, f.id))
    groups = []
    for name in sorted(points):
        times, events = [p[0] for p in points[name]], [p[1] for p in points[name]]
        curve = kaplan_meier(times, events)
        groups.append({"group": name, "n": len(times), "events": sum(events),
                       "files": [p[2] for p in points[name]], "curve": curve,
                       "median": median(curve), "small": len(times) < MIN_GROUP})
    test = (logrank({g["group"]: ([r[0] for r in points[g["group"]]],
                                  [r[1] for r in points[g["group"]]]) for g in groups})
            if len(groups) >= 2 else {"reason": "one group or none: there is nothing to compare"})
    n = sum(g["n"] for g in groups)
    notes = [f"{NAMES[endpoint].capitalize()} in days from each file's origin"
             + (f", from a landmark at day {landmark_days:g}" if landmark_days is not None
                else "")
             + f": {count(n, 'file', 'files')} in {count(len(groups), 'group', 'groups')} by "
               f"{label}; {count(len(left_out), 'file', 'files')} left out."]
    if fallback:
        notes.append(f"{count(fallback, 'file has', 'files have')} no diagnosis event and "
                     f"{'counts' if fallback == 1 else 'count'} from the earliest dated entry.")
    if landmark_days is not None:
        notes.append("Landmark analysis: only files followed past the landmark count, and time "
                     "starts there; " + ("the grouping read only the entries dated up to each "
                                         "file's landmark." if callable(by) else
                                         "a profile field has no date in the patient's course, "
                                         "so it is read as it is now and cannot be checked as "
                                         "known at the landmark."))
    if mixed:
        notes.append("Synthetic files are left out: they are never mixed with public or local "
                     "files in one curve.")
    if synthetic:
        notes.append("Every file here is synthetic: the result describes synthetic data, not "
                     "patients.")
    notes.append(f"Kaplan-Meier estimates with 95% log(-log) intervals: {DESCRIBES}.")
    return {"endpoint": endpoint, "by": label, "landmark_days": landmark_days,
            "after_origin": after_origin, "groups": groups, "logrank": test,
            "left_out": left_out, "synthetic": synthetic, "evidence": INFERENCE,
            "notes": notes, "text": " ".join(notes)}
