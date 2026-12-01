"""Labs: each analyte's values over time, the latest against its reference interval, and marker
rules given as data (``labs_markers``: EGTM, PCWG3, GCIG, IMWG, ELN). A rule names its source and
the cancers that source covers, and is applied only to files of those cancers. The EGTM rule
keeps its rise keys (``labs:<analyte>:rise:EGTM breast``); the others are
``labs:<analyte>:marker:<rule name>``.

In depth (``labs_kinetics``, ``labs_grades``): a log-linear fit per analyte (model inference),
treatment windows with baselines, the CTCAE v5.0 grade of each value (an observed value against
a guideline threshold; the latest value of an analyte at grade 3 or higher is an alert, the
kit's choice) and the eGFR from the latest creatinine
(2021 CKD-EPI, model inference). No rise, fall or doubling-time alert comes from the kinetics:
only a rule with a published source for the file's cancer raises one."""

from __future__ import annotations

import math
from dataclasses import dataclass

from tumorkit.intake import labs_reference
from tumorkit.model import (
    GUIDELINE,
    IMPLEMENTED,
    INFERENCE,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    finite,
    is_date,
    show_date,
)
from tumorkit.workbench import Workbench, labs_grades, labs_kinetics, labs_markers, register


@dataclass(frozen=True)
class RiseRule:
    """A rise of ``pct`` percent or more over the previous value of one of ``analytes``, with
    the new value above its interval when ``needs_above_interval``. ``name`` is short and goes
    into the keys (``labs:<analyte>:rise:<name>``), so two rules on one analyte stay apart.
    A thin view of a ``labs_markers.MarkerRule`` whose reference is the previous value (EGTM),
    kept so the rise keys and the parts that read ``RULES`` stay as they were."""
    analytes: tuple
    pct: float
    needs_above_interval: bool
    source: Source
    cancers: tuple
    confirm: str     # what a rise still needs before it is trusted
    name: str

    def text(self) -> str:
        above = ", the new value above its reference interval" if self.needs_above_interval else ""
        return f"a rise of {self.pct:g} percent or more over the previous value{above}"


RULES = [RiseRule(m.analytes, m.pct, m.needs_above_interval, m.source, m.cancers, m.asks, m.name)
         for m in labs_markers.RULES if m.reference == "previous"]


def rise_rules_for(cancer: str) -> list[RiseRule]:
    """The rise rules whose source covers ``cancer``, names matched as the marker rules match
    them (``labs_markers.covers``)."""
    return [r for r in RULES if labs_markers.covers(r.cancers, cancer)]


def _flag(value, low, high) -> str:
    if low is None and high is None:
        return "no interval"
    if high is not None and value > high:
        return "high"
    if low is not None and value < low:
        return "low"
    return "in range"


def _refused(e) -> str:
    """Why a lab entry is left out of every series, or "" (a file changed by hand or in memory:
    the model refuses these when a version is added or a file is loaded)."""
    d = e.details
    if not isinstance(d, dict):
        return "its details are not an object"
    if not finite(d.get("value")):
        return f"its value {str(d.get('value'))[:40]!r} is not a finite number"
    if e.date is not None and not is_date(e.date):
        return f"its date {str(e.date)[:40]!r} is not an ISO date"
    return ""


def _limit(x):
    return x if finite(x) else None


def _name(e) -> str:
    name = e.details.get("analyte") if isinstance(e.details, dict) else None
    return name if isinstance(name, str) and name.strip() else e.name


def left_out(file: PatientFile) -> list[dict]:
    """Each lab entry ``series`` leaves out (``value_left_out`` 1), or whose limit it leaves out
    (0), with its analyte and the reason."""
    out = []
    for e in file.active:
        if e.kind != "lab":
            continue
        why, gone = _refused(e), 1
        if not why:
            bad = [k for k in ("low", "high") if e.details.get(k) is not None
                   and _limit(e.details[k]) is None]
            why, gone = (f"its {' and '.join(bad)} limit is not a finite number: the value is "
                         "compared without it" if bad else ""), 0
        if why:
            out.append({"entry_id": e.id, "analyte": _name(e), "reason": why,
                        "value_left_out": gone})
    return out


def series(file: PatientFile) -> dict[str, list[dict]]:
    """Each analyte's values in date order (undated last). An entry ``left_out`` names is not
    in it, and a limit that is not a finite number is None (never compared)."""
    out: dict[str, list[dict]] = {}
    for e in by_date(x for x in file.active if x.kind == "lab" and not _refused(x)):
        d = e.details
        low, high = _limit(d.get("low")), _limit(d.get("high"))
        out.setdefault(_name(e), []).append({
            "date": e.date, "value": d["value"], "unit": d.get("unit", ""), "low": low,
            "high": high, "ref_source": d.get("ref_source", ""),
            "ref_cite": d.get("ref_cite", ""), "entry_id": e.id,
            "flag": _flag(d["value"], low, high)})
    return out


def _interval(p: dict) -> str:
    """The interval and where it came from: the lab report's own, or the reference table's."""
    low, high = p["low"], p["high"]
    if low is None and high is None:
        return "no reference interval given"
    span = (f"{low:g} to {high:g}" if low is not None and high is not None
            else f"below {high:g}" if high is not None else f"above {low:g}")
    cite = f" ({p['ref_cite']})" if p["ref_cite"] else ""
    where = {"the lab report": ", the lab report's own interval",
             "reference table": f", from the reference table{cite}"}.get(
        p["ref_source"] if isinstance(p["ref_source"], str) else "",  # a hand-edited file
        f", source not stated{cite}")
    return f"reference {span}{where}"


def _dated(points: list[dict]) -> list[dict]:
    return [p for p in points if p["date"]]


def _rises(file: PatientFile) -> list[tuple]:
    """(analyte, rule, previous point, latest point, percent) for each rise a rule finds."""
    out = []
    for analyte, points in series(file).items():
        dated = _dated(points)
        if len(dated) < 2:
            continue
        before, after = dated[-2], dated[-1]
        if before["unit"] != after["unit"] or before["value"] <= 0:
            continue
        pct = (after["value"] - before["value"]) / before["value"] * 100
        for rule in rise_rules_for(file.cancer):
            if (analyte in rule.analytes and pct >= rule.pct
                    and (not rule.needs_above_interval or after["flag"] == "high")):
                out.append((analyte, rule, before, after, pct))
    return out


def rises(file: PatientFile) -> list[dict]:
    """Each rise a rule finds (the latest two dated values of an analyte, in one unit): the
    analyte, the ``RiseRule``, the earlier and later points as ``series`` gives them, and the
    percent change. For other workbenches, so they need not read alert keys."""
    return [{"analyte": a, "rule": r, "before": b, "after": x, "pct": pct}
            for a, r, b, x, pct in _rises(file)]


def kinetics(file: PatientFile) -> dict[str, dict]:
    """``labs_kinetics.summary`` of each analyte's dated values in one unit, with its points."""
    out = {}
    for analyte in series(file):
        points = labs_kinetics.series(file, analyte)
        if points:
            out[analyte] = {**labs_kinetics.summary(points), "points": points,
                            "split": points[0]["split"]}
    return out


WIDER_INTERVAL = ("the interval is the reference table's wider of the female and male intervals "
                  "(no sex of female or male in the profile), so the grade may be lower than "
                  "with the patient's own limits")


def _window_of(windows: list[dict], d: str | None) -> dict | None:
    """The treatment window a dated value falls in: the latest treatment that started before it
    (a value on the start day is that treatment's baseline, not on it), up to that treatment's
    end; None before any treatment, after the latest one ended, or for an undated value."""
    started = [w for w in windows if d and w["start"] < d]
    if not started:
        return None
    w = started[-1]
    return w if w["end"] == "ongoing" or d <= w["end"] else None


def limits(file: PatientFile, analyte: str, p: dict) -> tuple:
    """(low, high, note) to grade ``p`` against: the entry's own interval, except that an
    interval from the reference table becomes the one for the profile's sex; with no sex it
    stays the wider of both. ``note`` says which, since the value's Reference column shows the
    wider one. Any page that divides a value by its upper limit uses this one (the organ
    workbench does), so two pages never grade one value against two limits."""
    row = labs_reference.ANALYTES.get(analyte, {})
    if p["ref_source"] != "reference table" or not row.get("by_sex") or p["unit"] != row["unit"]:
        return p["low"], p["high"], ""
    sex = file.profile.get("sex")
    own = labs_reference.reference_for_sex(analyte, sex)
    if not own:
        return p["low"], p["high"], WIDER_INTERVAL
    low, high = own
    return low, high, (f"the reference table's {sex.strip().lower()} interval ({low:g} to "
                       f"{high:g} {p['unit']}), from the profile's sex; the value's Reference "
                       "column shows the wider of both sexes")


def grades(file: PatientFile) -> list[dict]:
    """The CTCAE v5.0 grade of every value of a graded analyte (by analyte, each in date
    order): the point, the limits used, the baseline and ``labs_grades.grade``'s result. A value
    inside a treatment's window (``_window_of``) is graded against that treatment's baseline;
    with no baseline for it, or outside every window, it is graded without one."""
    windows = labs_kinetics.windows(file)
    out = []
    for analyte, points in series(file).items():
        if analyte not in labs_grades.GRADES["5.0"]:
            continue
        for p in points:
            w = _window_of(windows, p["date"])
            base = w["analytes"].get(analyte, {}).get("baseline") if w else None
            if base and base["unit"] != p["unit"]:
                base = None
            low, high, note = limits(file, analyte, p)
            g = labs_grades.grade(analyte, p["value"], p["unit"], low, high,
                                  base["value"] if base else None)
            if g and note:  # graded or not, the grade says which limits it used
                g = ({**g, "rule": f"{g['rule']}; {note}"} if g["grade"]
                     else {**g, "reason": f"{g['reason']}; {note}"})
            out.append({"analyte": analyte, "point": p, "low": low, "high": high,
                        "interval_note": note, "window": w["name"] if w else "",
                        "baseline": base, "grade": g})
    return out


def kidney(file: PatientFile) -> dict:
    """The eGFR from the latest dated creatinine (``result``), or None and the ``reason``.
    Age is the year of the value minus the profile's birth year, so it is known to within a
    year."""
    points = labs_kinetics.series(file, "Creatinine")
    p = points[-1] if points else None

    def none(reason):
        return {"result": None, "reason": reason, "point": p}

    if p is None:
        return none("no dated creatinine value")
    try:  # a hand-edited "mg/dl" or "umol/L" converts as intake converts it
        _name, mg_dl, _unit, _known = labs_reference.canonical("Creatinine", p["value"],
                                                               str(p["unit"]))
    except ValueError:
        return none(f"the creatinine is in {str(p['unit'])[:40]}, which the reference table "
                    "does not convert to mg/dL")
    profile = file.profile
    sex, year = profile.get("sex"), profile.get("birth_year")
    if not (isinstance(sex, str) and sex.strip().lower() in ("female", "male")):
        return none("the profile has no sex of female or male: the equation needs it")
    if isinstance(year, bool) or not isinstance(year, int):
        return none("the profile has no birth year: the equation needs the age")
    if file.dates == "relative":
        return none("this file's dates are relative, so the age at the value is not known")
    age = int(p["date"][:4]) - year
    result = labs_grades.egfr(mg_dl, age, sex)
    if result is None:
        return none(f"age {age} at the value: the equation is for adults (18 and over)"
                    if age < 18 else "the creatinine is not above zero")
    return {"result": result, "reason": "", "point": p}


def per_30_days(slope: float) -> float | None:
    """The percent change over 30 days at ``slope`` (natural log per day); None when it is
    beyond what a float holds."""
    try:
        return (math.exp(30 * slope) - 1) * 100
    except OverflowError:
        return None


def days_text(days: float) -> str:
    return "more than 100 years" if days > 36525 else f"{days:.0f} days"


LEVEL_PCT = 0.5  # under half a percent per 30 days reads as level (a display choice)


def kinetics_text(file: PatientFile, analyte: str, fit: dict) -> str:
    slope, pct = fit["slope_per_day"], per_30_days(fit["slope_per_day"])
    time = ""
    if pct is not None and abs(pct) < LEVEL_PCT:
        move = f"held level (under {LEVEL_PCT:g} percent per 30 days)"
    else:
        rate = "beyond range" if pct is None else f"about {abs(pct):.0f} percent"
        move = f"{'rose' if slope > 0 else 'fell'} {rate} per 30 days"
        name = "doubling time" if slope > 0 else "half-life"
        a, b = fit["time_ci"]
        upper = days_text(b) if b is not None else "no upper bound"
        time = (f"; {name} {days_text(fit['doubling_days'] or fit['half_life_days'])} "
                f"(95% interval {days_text(a)} to {upper})")
    return (f"{analyte} {move} over {fit['n']} values ({show_date(file, fit['from'])} to "
            f"{show_date(file, fit['to'])}){time} (log-linear fit; it describes these values and "
            "predicts nothing).")


def _grade_key(row: dict) -> str:
    return f"labs:{row['analyte']}:grade:{row['point']['entry_id']}"


def _graded(file: PatientFile) -> list[dict]:
    return [r for r in grades(file) if r["grade"] and r["grade"]["grade"]]


def _grade_text(file: PatientFile, r: dict) -> str:
    p = r["point"]
    return f"{r['analyte']} {p['value']:g} {p['unit']} on {show_date(file, p['date'])}: " \
           f"{r['grade']['rule']}."


def findings(file: PatientFile) -> list[Finding]:
    out = []
    for analyte, points in series(file).items():
        p = (_dated(points) or points)[-1]
        out.append(Finding(
            f"labs:{analyte}:latest",
            f"{analyte} {p['value']:g} {p['unit']} on {show_date(file, p['date'])} "
            f"({p['flag']}; {_interval(p)}).",
            OBSERVED, "labs", (p["entry_id"],),
            {"value": p["value"], "unit": p["unit"], "ref_source": p["ref_source"],
             "ref_cite": p["ref_cite"]}))
    for analyte, rule, before, after, pct in _rises(file):
        out.append(Finding(
            f"labs:{analyte}:rise:{rule.name}",
            f"{analyte} rose {pct:.0f} percent, from {before['value']:g} to {after['value']:g} "
            f"{after['unit']} ({show_date(file, before['date'])} to "
            f"{show_date(file, after['date'])}; {_interval(after)}).",
            OBSERVED, "labs", (before["entry_id"], after["entry_id"]), {"value": pct,
                                                                        "unit": "percent"}))
    out += labs_markers.findings_and_alerts(file)[0]
    for analyte, k in kinetics(file).items():
        fit = k["fit"]
        if fit:
            lo, hi = fit["slope_ci"]
            out.append(Finding(
                f"labs:{analyte}:kinetics", kinetics_text(file, analyte, fit), INFERENCE, "labs",
                tuple(p["entry_id"] for p in k["points"]),
                {"value": fit["slope_per_day"], "unit": "natural log per day",
                 "uncertainty": (hi - lo) / 2, "slope_ci": fit["slope_ci"],
                 "doubling_days": fit["doubling_days"], "half_life_days": fit["half_life_days"],
                 "time_ci": fit["time_ci"], "n": fit["n"], "method": fit["method"],
                 "source": fit["source"].cite}))
    for r in _graded(file):
        g = r["grade"]
        out.append(Finding(
            _grade_key(r), _grade_text(file, r), OBSERVED, "labs", (r["point"]["entry_id"],),
            {"value": g["grade"], "unit": f"CTCAE v{g['version']} grade", "term": g["term"],
             "source": g["source"].cite}))
    k = kidney(file)
    if k["result"]:
        e, p = k["result"], k["point"]
        out.append(Finding(
            "labs:Creatinine:egfr",
            f"eGFR {e['value']:.0f} {e['unit']} from creatinine {e['creatinine_mg_dl']:g} mg/dL "
            f"on {show_date(file, p['date'])}, age about {e['age']:g} (from the birth year), "
            f"{e['sex']} (2021 CKD-EPI, no race term; {e['uncertainty_note']}).",
            INFERENCE, "labs", (p["entry_id"],),
            {"value": e["value"], "unit": e["unit"], "uncertainty": e["uncertainty"],
             "source": e["source"].cite}))
    return out


# The kit's choice, not CTCAE's: an alert at grade 3 or higher, resting on CTCAE v5.0's
# description of grade 3 (introduction, page 2) as severe or medically significant
GRADE_ALERT = 3


def alerts(file: PatientFile) -> list[Alert]:
    out = [Alert(
        f"{analyte} rose {pct:.0f} percent to {after['value']:g} {after['unit']} "
        f"({_interval(after)})",
        OBSERVED, rule.text(), rule.source, after["date"], "moderate",
        f"One rise in one specimen; {rule.confirm}.", 2, ("labs", after["entry_id"]),
        f"labs:{analyte}:rise:{rule.name}")
        for analyte, rule, _before, after, pct in _rises(file)]
    out += labs_markers.findings_and_alerts(file)[1]
    latest = {a: (_dated(points) or points)[-1]["entry_id"] for a, points in series(file).items()}
    for r in _graded(file):  # the latest value of each analyte; earlier ones stay findings
        g, p = r["grade"], r["point"]
        if g["grade"] >= GRADE_ALERT and p["entry_id"] == latest[r["analyte"]]:
            out.append(Alert(
                f"{r['analyte']} {p['value']:g} {p['unit']}: CTCAE v{g['version']} grade "
                f"{g['grade']} ({g['term']})",
                OBSERVED, g["rule"], g["source"], p["date"], "strong",
                "An observed value against a published grade; the grade does not say what "
                "caused it.", 2, ("labs", p["entry_id"]), _grade_key(r)))
    return out


def summary(file: PatientFile) -> dict:
    s = series(file)
    if not s:
        return {"headline": "No lab results", "lines": [], "count": 0}
    outside = sum((_dated(v) or v)[-1]["flag"] in ("high", "low") for v in s.values())
    return {"headline": f"{count(len(s), 'analyte', 'analytes')}, {outside} outside the "
                        "reference interval",
            "lines": [f.text for f in findings(file)], "count": sum(len(v) for v in s.values())}


def methods() -> list[dict]:
    return [{"rule": "the latest value against the reference interval printed on the lab report, "
                     "else the kit's reference table (each value says which)",
             "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"}] + [
        {"rule": f"{r.name}: {r.text()}; it compares the latest two dated values"
                 + "".join(f"; {labs_markers.read_text(m)}" for m in labs_markers.RULES
                           if m.name == r.name),
         "source": r.source, "status": IMPLEMENTED,
         "applies_to": f"{', '.join(r.analytes)} in {', '.join(r.cancers)} cancer"}
        for r in RULES] + methods_in_depth() + labs_markers.methods()


def methods_in_depth() -> list[dict]:
    """The rules of the kinetics, windows, grades and eGFR (the end of ``methods``)."""
    k, g = labs_kinetics, labs_grades
    graded = ", ".join(g.GRADES["5.0"])
    return [
        {"rule": f"kinetics: {k.FIT_METHOD}, with a 95% interval from the fit (model inference; "
                 "no alert comes from it)", "source": k.FIT_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every analyte with values in one unit, every cancer"},
        {"rule": "treatment windows: the baseline, the nadir on treatment and the first value "
                 "after it", "source": k.BASELINE_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every dated treatment entry"},
        {"rule": "the patient's own range before the first treatment", "source": k.BAND_SOURCE,
         "status": IMPLEMENTED, "applies_to": "every analyte"},
        {"rule": "two analytes that move together: rank correlation, and which one leads",
         "source": k.PAIR_SOURCE, "status": IMPLEMENTED, "applies_to": "any two analytes"},
        {"rule": "CTCAE v5.0 laboratory grades of each value, against the treatment's baseline "
                 "inside a treatment window; a reference-table interval is taken for the "
                 "profile's sex", "source": Source(GUIDELINE, g.CTCAE_V5),
         "status": IMPLEMENTED, "applies_to": f"{graded}, every cancer"},
        {"rule": f"an alert when the latest value of an analyte is CTCAE grade {GRADE_ALERT} or "
                 "higher: the kit's choice, not CTCAE's, resting on CTCAE's description of grade "
                 "3 as severe or medically significant", "source": Source(
                     GUIDELINE, f"{g.CTCAE_V5}; introduction, page 2 (grade 3)"),
         "status": IMPLEMENTED, "applies_to": f"{graded}, every cancer"},
        {"rule": "eGFR from the latest creatinine: the 2021 CKD-EPI creatinine equation, without "
                 "race", "source": g.CKD_EPI_2021, "status": IMPLEMENTED,
         "applies_to": "creatinine (converted to mg/dL), adults with sex and birth year in the "
                       "profile"}]


WORKBENCH = register(Workbench(
    key="labs", title="Labs", kinds=("lab",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.labs:render"))
