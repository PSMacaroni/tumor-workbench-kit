"""Lab kinetics: how one analyte moves over time and around treatment.

Plain arithmetic on observed values, and one fit: a least-squares line through the natural log
of the values against days (log-linear), which gives a rate, a doubling time or half-life and a
95% interval from the fit. A fit is a model inference: it describes the values it was given and
is not a prediction. Every minimum and window here is a placeholder and says so. Standard
library only (adapted from MuFFLe++ ``workbench/labs.py``: kinetics, baseline_band,
therapy_windows, cross_marker; the docs/labs.md there).
"""

from __future__ import annotations

import math
import statistics
from datetime import date

from tumorkit.model import (
    INFERENCE,
    OBSERVED,
    PLACEHOLDER,
    PatientFile,
    Source,
    by_date,
    count,
    is_date,
)

FIT_POINTS, FIT_DAYS = 3, 14
FIT_SOURCE = Source(PLACEHOLDER, "a log-linear fit needs at least 3 dated values over at least 14 "
                                 "days: a placeholder minimum, not a validated one")
FIT_METHOD = "least squares on the natural log of the value against days (log-linear)"
BASELINE_DAYS = 30
BASELINE_SOURCE = Source(PLACEHOLDER, "a baseline is the last value on or before a treatment's "
                                      "start and at most 30 days before it: a placeholder window")
BAND_POINTS = 3
BAND_SOURCE = Source(PLACEHOLDER, "the patient's own range: the median, lowest and highest of at "
                                  "least 3 values before the first treatment; a placeholder "
                                  "definition")
PAIR_DAYS, PAIR_MIN, LEAD_MIN = 3, 4, 8
PAIR_SOURCE = Source(PLACEHOLDER, "two values at most 3 days apart count as one date, and at least "
                                  "4 such dates are needed; a leader is named only with at least "
                                  "8 pairs one shared date apart, as the larger of the two rank "
                                  "correlations one date apart: placeholders, not validated")
# Student's t, two-sided 95%, for 1 to 30 degrees of freedom (checked by numerical integration)
T975 = (12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179,
        2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064,
        2.060, 2.056, 2.052, 2.048, 2.045, 2.042)


def _t975(df: int) -> float:
    """Student's t quantile for a 95% interval; past 30 degrees of freedom the Cornish-Fisher
    expansion around the normal quantile (within 0.001 of the exact value there)."""
    if df <= len(T975):
        return T975[df - 1]
    z = statistics.NormalDist().inv_cdf(0.975)
    return z + (z ** 3 + z) / (4 * df) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * df ** 2)


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _days(a: str, b: str) -> int:
    return (date.fromisoformat(b) - date.fromisoformat(a)).days


def _listed(points) -> list:
    """``points`` when it is a list or tuple, else nothing (outside input never raises)."""
    return list(points) if isinstance(points, (list, tuple)) else []


def series(file: PatientFile, analyte: str) -> list[dict]:
    """The dated values of one analyte in date order, in one unit: the run of the latest value's
    unit. When the unit changed, every point's ``split`` says how many earlier values were left
    out and in which unit; otherwise ``split`` is empty. Nothing for a name that is not text."""
    from tumorkit.workbench import labs  # labs imports this module

    if not isinstance(analyte, str):
        return []
    points = [p for p in labs.series(file).get(analyte, []) if p["date"]]
    if not points:
        return []
    unit, start = points[-1]["unit"], len(points)
    while start and points[start - 1]["unit"] == unit:
        start -= 1
    left = points[:start]
    split = ""
    if left:
        units = ", ".join(dict.fromkeys(str(p["unit"])[:40] or "no unit" for p in left))
        split = (f"{count(len(left), 'earlier value', 'earlier values')} in {units} left "
                 "out: a change of unit starts the series again")
    return [{**p, "split": split} for p in points[start:]]


def _fit(points: list[dict]) -> dict:
    """The log-linear fit of dated, positive values; ``why`` says why there is none."""
    n = len(points)
    if n < FIT_POINTS:
        return {"why": f"no fit: {count(n, 'dated value', 'dated values')} above zero, at least "
                       f"{FIT_POINTS} are needed (placeholder minimum)"}
    span = _days(points[0]["date"], points[-1]["date"])
    if span < FIT_DAYS:
        return {"why": f"no fit: the values span {span} days, at least {FIT_DAYS} are needed "
                       "(placeholder minimum)"}
    xs = [_days(points[0]["date"], p["date"]) for p in points]
    ys = [math.log(p["value"]) for p in points]
    xm, ym = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - xm) ** 2 for x in xs)
    slope = sum((x - xm) * (y - ym) for x, y in zip(xs, ys, strict=True)) / sxx
    resid = sum((y - ym - slope * (x - xm)) ** 2 for x, y in zip(xs, ys, strict=True))
    half = _t975(n - 2) * math.sqrt(resid / (n - 2) / sxx)
    lo, hi = slope - half, slope + half
    out = {"slope_per_day": slope, "slope_ci": (lo, hi), "n": n, "days": span,
           "from": points[0]["date"], "to": points[-1]["date"], "method": FIT_METHOD,
           "evidence": INFERENCE, "source": FIT_SOURCE, "doubling_days": None,
           "half_life_days": None, "time_ci": None, "why": ""}
    if slope:
        name = "doubling_days" if slope > 0 else "half_life_days"
        out[name] = math.log(2) / abs(slope)
        same = [abs(s) for s in (lo, hi) if s * slope > 0]
        # the interval of the time: from the steeper end of the slope's interval to the flatter;
        # when the slope's interval reaches zero or past it, the time has no upper bound (None)
        out["time_ci"] = (math.log(2) / max(same),
                          math.log(2) / min(same) if len(same) == 2 else None)
    return out


def summary(points) -> dict:
    """First, latest, change from the first, nadir and peak with their dates, percent change
    from the nadir, and the log-linear fit when there are enough values (``fit`` is None and
    ``why_no_fit`` says why otherwise). Points without an ISO date or a finite value are
    refused and counted; values of zero or below are left out of the fit and the result says
    so. Points in more than one unit get no summary: split the series first."""
    good = [p for p in _listed(points) if isinstance(p, dict) and is_date(p.get("date"))
            and _finite(p.get("value"))]
    good.sort(key=lambda p: p["date"])  # stable: same-day values keep their order
    refused = len(_listed(points)) - len(good)
    out = {"n": len(good), "refused": (f"{count(refused, 'value', 'values')} without an ISO date "
                                       "or a finite number refused" if refused else ""),
           "fit": None, "why_no_fit": "", "left_out": ""}
    units = list(dict.fromkeys(str(p.get("unit", "")) for p in good))
    if not good:
        return {**out, "why_no_fit": "no fit: no dated values"}
    if len(units) > 1:
        return {**out, "why_no_fit": f"no summary: values in more than one unit "
                                     f"({', '.join(u[:40] for u in units)}); split the series "
                                     "first"}

    def at(p):
        return {"date": p["date"], "value": p["value"]}

    first, latest = good[0], good[-1]
    nadir = min(good, key=lambda p: p["value"])  # the earliest of equal values
    peak = max(good, key=lambda p: p["value"])
    out.update(unit=units[0], first=at(first), latest=at(latest), nadir=at(nadir), peak=at(peak),
               change=latest["value"] - first["value"],
               change_pct=((latest["value"] - first["value"]) / first["value"] * 100
                           if first["value"] > 0 else None),
               from_nadir_pct=((latest["value"] - nadir["value"]) / nadir["value"] * 100
                               if nadir["value"] > 0 else None))
    positive = [p for p in good if p["value"] > 0]
    if len(positive) < len(good):
        out["left_out"] = (f"{count(len(good) - len(positive), 'value', 'values')} of zero or "
                           "below left out of the log fit")
    fit = _fit(positive)
    if fit["why"]:
        out["why_no_fit"] = fit["why"]
    else:
        out["fit"] = fit
    return out


def line_starts(file: PatientFile) -> tuple[list[str], str]:
    """The dated starts of the file's lines of therapy, in order, as the treatment workbench
    reconstructs them (``treatment.lines``: a course of drugs given alongside never starts a
    line), and "" or why there are none. The one place the labs workbench takes line starts
    from; ``windows`` stays per treatment entry, for the baselines of the grades."""
    from tumorkit import workbench

    if "treatment" not in workbench.WORKBENCHES:
        return [], "no treatment workbench is registered, so no line of therapy is known"
    try:
        from tumorkit.workbench import treatment
    except ImportError:
        return [], "the treatment workbench could not be loaded, so no line of therapy is known"
    starts = sorted({x["start"] for x in treatment.lines(file) if is_date(x["start"])})
    return starts, "" if starts else "no dated line of therapy in the file"


def _treatments(file: PatientFile) -> list:
    return by_date(e for e in file.active if e.kind == "treatment" and is_date(e.date))


def windows(file: PatientFile) -> list[dict]:
    """One row per dated treatment entry: its start, its end (or "ongoing"), and for each
    analyte the baseline (the last value on or before the start, at most ``BASELINE_DAYS``
    before it: a placeholder window), the nadir on treatment (after the start, up to the end)
    and the first value after the end."""
    from tumorkit.workbench import labs

    analytes = {a: series(file, a) for a in labs.series(file)}
    out = []
    for t in _treatments(file):
        # a hand-edited end date that is not an ISO date counts as not recorded
        start, end = t.date, t.end_date if is_date(t.end_date) else None
        rows = {}
        for analyte, points in analytes.items():
            before = [p for p in points if p["date"] <= start]
            base = before[-1] if before and _days(before[-1]["date"], start) <= BASELINE_DAYS \
                else None
            on = [p for p in points if p["date"] > start and (end is None or p["date"] <= end)]
            after = next((p for p in points if end is not None and p["date"] > end), None)
            rows[analyte] = {
                "baseline": base,
                "baseline_note": "" if base else f"no value in the {BASELINE_DAYS} days up to the "
                                                 "start (placeholder window)",
                "nadir": min(on, key=lambda p: p["value"]) if on else None,
                "after": after,
                "after_note": "ongoing: no value after it yet" if end is None
                else ("" if after else "no value after the end")}
        out.append({"name": t.name, "entry_id": t.id, "start": start,
                    "end": end or "ongoing", "analytes": rows, "source": BASELINE_SOURCE})
    return out


def baseline_band(points, before: str | None = None) -> dict | None:
    """The patient's own range before ``before`` (a date, usually the first treatment's start;
    values on that day count): the median, lowest and highest of at least ``BAND_POINTS``
    values in one unit, else None (also for a ``before`` that is not an ISO date)."""
    if before is not None and not is_date(before):
        return None
    pts = [p for p in _listed(points) if isinstance(p, dict) and is_date(p.get("date"))
           and _finite(p.get("value")) and (before is None or p["date"] <= before)]
    if len(pts) < BAND_POINTS or len({str(p.get("unit", "")) for p in pts}) > 1:
        return None
    values = [p["value"] for p in pts]
    dates = sorted(p["date"] for p in pts)
    return {"median": statistics.median(values), "low": min(values), "high": max(values),
            "n": len(pts), "from": dates[0], "to": dates[-1], "unit": pts[0].get("unit", ""),
            "evidence": OBSERVED, "source": BAND_SOURCE}


def _ranks(values: list) -> list[float]:
    """Ranks from 1, ties sharing their average rank."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def _spearman(x: list, y: list) -> float | None:
    """Spearman's rank correlation; None when either side does not vary."""
    try:
        return statistics.correlation(_ranks(x), _ranks(y))
    except statistics.StatisticsError:
        return None


def moves_together(file: PatientFile, a: str, b: str) -> dict | None:
    """For two analytes with at least ``PAIR_MIN`` shared dates (values at most ``PAIR_DAYS``
    apart, each value used once), the rank correlation with its n, and the two correlations
    one shared date apart with theirs (``lagged_n``): a model inference. ``lead`` is named only
    with at least ``LEAD_MIN`` lagged pairs: the analyte whose values correlate more strongly
    with the other's next value than the two do at the same date, with ``lead_days`` the median
    gap between shared dates. None when there are too few shared dates or a side does not
    vary."""
    sa, sb = series(file, a), series(file, b)
    pairs, used = [], set()
    for p in sa:
        near = [(abs(_days(p["date"], q["date"])), i) for i, q in enumerate(sb)
                if i not in used and abs(_days(p["date"], q["date"])) <= PAIR_DAYS]
        if near:
            i = min(near)[1]
            used.add(i)
            pairs.append((p, sb[i]))
    if a == b or len(pairs) < PAIR_MIN:
        return None
    va, vb = [p["value"] for p, _ in pairs], [q["value"] for _, q in pairs]
    rho = _spearman(va, vb)
    if rho is None:
        return None
    lagged = len(pairs) - 1                # pairs one shared date apart
    a_first = _spearman(va[:-1], vb[1:])   # a now against b at the next shared date
    b_first = _spearman(vb[:-1], va[1:])
    lead, gap = None, None
    if lagged < LEAD_MIN:
        said = (f"too few shared dates to say whether one leads ({lagged} lagged pairs, "
                f"{LEAD_MIN} needed: placeholder)")
    else:
        steps = [(abs(r), name) for r, name in ((a_first, a), (b_first, b)) if r is not None]
        best = max(steps, default=None)
        if best and best[0] > abs(rho) and [s[0] for s in steps].count(best[0]) == 1:
            lead = best[1]
            gap = statistics.median(_days(p["date"], q["date"])
                                    for (p, _), (q, _) in zip(pairs, pairs[1:], strict=False))
        said = (f"{lead} leads by a median {gap:g} days between shared dates" if lead
                else "neither leads at this spacing")
    return {"a": a, "b": b, "n": len(pairs), "rho": rho,
            "rho_a_first": a_first, "rho_b_first": b_first, "lagged_n": lagged,
            "lead": lead, "lead_days": gap,
            "pairs": [(p["date"], p["value"], q["date"], q["value"]) for p, q in pairs],
            "text": (f"{a} and {b}: rank correlation {rho:+.2f} over {len(pairs)} shared dates; "
                     f"{said} (model inference; correlation is not causation)"),
            "evidence": INFERENCE, "source": PAIR_SOURCE}
