"""Tumour-marker rules as data: one general rule, and the published criteria written in it.

A ``MarkerRule`` says what a marker value is compared with (the previous value, the nadir, the
baseline before treatment, the upper limit of the interval), by how much (a percent, a multiple,
an absolute amount in a stated unit), from when (a time after the start of treatment before which
a value does not count) and how it is confirmed (a later value, at least so many days later, that
still meets it). Each rule applies only to files of the cancers its source covers, and says where
it was read (``read_in``). A rule met is an observed fact: recorded values against a published
threshold, "by the marker rule". It is not a radiological finding, and nothing here says the
disease progressed or responded, or what to do.

The start of treatment is the latest dated treatment entry that started on or before the
marker's latest value, as ``labs_kinetics.windows`` reads them. Standard library only.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from datetime import date

from tumorkit.model import (
    GUIDELINE,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    PatientFile,
    Source,
    count,
    finite,
    show_date,
)

STATUSES = ("met and confirmed", "met, not confirmed", "not met", "cannot be assessed")
MET = STATUSES[:2]

PROSTATE = ("prostate", "prostate cancer", "prostate adenocarcinoma",
            "castration-resistant prostate cancer", "crpc", "mcrpc", "nmcrpc")
OVARIAN = ("ovarian", "ovarian cancer", "ovary", "epithelial ovarian cancer",
           "high-grade serous ovarian cancer", "fallopian tube", "fallopian tube cancer",
           "primary peritoneal", "primary peritoneal cancer")
MYELOMA = ("myeloma", "multiple myeloma", "plasma cell myeloma")
CML = ("cml", "chronic myeloid leukemia", "chronic myeloid leukaemia",
       "chronic myelogenous leukemia", "chronic myelogenous leukaemia")

EGTM = Source(LITERATURE, "EGTM breast cancer recommendations (egtm.eu; Molina et al., Tumour Biol "
                          "2005)")  # the 0.1 rule's own cite, kept word for word
PCWG3 = Source(GUIDELINE, "PCWG3: Scher et al., J Clin Oncol 2016;34(12):1402-1418, "
                          "doi:10.1200/JCO.2015.64.2702, Table 5 (PSA) and the PSA doubling time "
                          "text; read on PMC (PMC4872347) 2026-11-16")
GCIG = Source(GUIDELINE, "GCIG CA-125 definitions: Rustin et al., Int J Gynecol Cancer "
                         "2011;21(2):419-423, doi:10.1097/IGC.0b013e3182070f17 (the 2004 "
                         "definitions, kept in 2011)")
IMWG = Source(GUIDELINE, "IMWG uniform response criteria: Durie et al., Leukemia 2006;20:1467-1473 "
                         "(progressive disease, serum M-component)")
ELN = Source(GUIDELINE, "ELN 2020: Hochhaus et al., Leukemia 2020;34:966-984, "
                        "doi:10.1038/s41375-020-0776-2, Table 4; read via Europe PMC (PMC7214240) "
                        "2026-11-16")
GCIG_READ = ("secondary: the GCIG CA-125 criteria as reproduced in Appendix C of a "
             "ClinicalTrials.gov protocol (NCT05041257, protocol IMGN853-0419 v2.0, 2021), read "
             "2026-11-16; the 2011 paper is paywalled and no GCIG-hosted page loaded")
IMWG_READ = ("secondary: the International Myeloma Foundation's page of the IMWG uniform response "
             "criteria (myeloma.org, adapted from Durie et al. 2006 and Kyle and Rajkumar 2009), "
             "read 2026-11-16; the page prints > where trial protocols print the same thresholds "
             "with ≥, and the kit reads ≥")
START_SOURCE = Source(PLACEHOLDER, "the start of treatment is the latest dated treatment entry "
                                   "that started on or before the marker's latest value, and "
                                   "every value after it counts: the kit's reading, a placeholder")
ELN_WINDOW = 30
ELN_SAMPLE = Source(PLACEHOLDER, "the 3-, 6- and 12-month value is the one nearest day 91, 182 or "
                                 "365 after the start of treatment, within 30 days (the earlier of "
                                 "two as near), and ELN's 'within 1-3 months' is read as 30 to 91 "
                                 "days: the kit's choice, a placeholder")
REFERENCES = ("previous", "nadir", "baseline", "upper limit")
WHATS = ("progression", "response", "milestone")
# a condition on the course before a row applies; each is read in ``_when``
WHEN = {"after a decline": "after a value below the baseline",
        "no decline": "with no value below the baseline",
        "raised, then normal": "the baseline above the upper limit and a later value within it",
        "raised, never normal": "the baseline above the upper limit and no later value within it",
        "normal before treatment": "the baseline within its interval"}


@dataclass(frozen=True)
class MarkerRule:
    """One published marker criterion as data. A field the rule does not use is None.

    ``pct`` is a rise over the reference in percent (a fall, for a response); ``factor`` a
    multiple of the reference; ``absolute`` an amount above the reference in ``unit`` (for a
    milestone: the value above which ``confirm_days`` applies). ``rise_alone`` is (start, amount):
    from a baseline of ``start`` or more, a rise of ``amount`` over the reference is enough by
    itself. ``step_pct``: each value from the event to its confirmation at most this percent above
    the one before (outside the interval). A milestone reads the value nearest ``at_day`` after
    the start against ``bands``, ((upper limit, category), ...), the last limit None."""
    name: str            # short, goes into the keys
    analytes: tuple
    cancers: tuple       # every name a file may use for the cancers the source covers
    what: str            # progression, response or milestone
    reference: str | None  # previous, nadir, baseline or upper limit
    source: Source
    read_in: str         # "primary", or "secondary: " and where
    says: str            # the criteria's own name for the event
    asks: str            # what the rule still requires before it counts, in its words
    pct: float | None = None
    factor: float | None = None
    absolute: float | None = None
    unit: str | None = None
    confirm_days: int | None = None
    confirm_within_days: int | None = None
    not_before_days: int | None = None
    needs_above_interval: bool | None = None
    when: str | None = None
    baseline_days: int | None = None
    baseline_at_least_uln: float | None = None
    rise_alone: tuple | None = None
    step_pct: float | None = None
    at_day: int | None = None
    bands: tuple | None = None

    def text(self) -> str:
        """The rule in plain words."""
        unit = f" {self.unit}" if self.unit else ""
        if self.what == "milestone":
            parts, low = [], None
            for upper, category in self.bands:
                parts.append(f"{category} {'at most' if low is None else 'above'} "
                             f"{(upper if low is None else low):g}{unit}"
                             + (f" up to {upper:g}" if low is not None and upper is not None
                                else ""))
                low = upper
            confirm = (f"; above {self.absolute:g}{unit} it is failure when a value "
                       f"{self.confirm_days} to {self.confirm_within_days} days later is also "
                       f"above {self.absolute:g}" if self.absolute is not None else "")
            return (f"the value nearest day {self.at_day} after the start of treatment (within "
                    f"{ELN_WINDOW} days): {', '.join(parts)}{confirm}")
        if self.reference == "previous":
            above = ", the new value above its reference interval" if self.needs_above_interval \
                else ""
            return f"a rise of {self.pct:g} percent or more over the previous value{above}"
        ref = {"nadir": "the nadir (the lowest value from the baseline on)",
               "baseline": "the baseline before treatment",
               "upper limit": "the upper limit of its interval"}[self.reference]
        if self.what == "response":
            out = f"a value at least {self.pct:g} percent below {ref}"
        else:
            amounts = [f"{self.pct:g} percent" if self.pct is not None else "",
                       f"{self.absolute:g}{unit}" if self.absolute is not None else ""]
            out = (f"a value at least {self.factor:g} times {ref}" if self.factor is not None
                   else f"a value at least {' and '.join(a for a in amounts if a)} above {ref}")
        if self.rise_alone:
            out += (f" (from a baseline of {self.rise_alone[0]:g}{unit} or more, a rise of "
                    f"{self.rise_alone[1]:g}{unit} is enough alone)")
        if self.when:
            out += f", {WHEN[self.when]}"
        if self.baseline_at_least_uln:
            out += f", the baseline at least {self.baseline_at_least_uln:g} times the upper limit"
        if self.baseline_days:
            out += f", the baseline at most {self.baseline_days} days before the start"
        if self.not_before_days:
            out += (f", counted from {self.not_before_days} days ({self.not_before_days // 7} "
                    "weeks) after the start")
        if self.confirm_days == 0:
            out += ", confirmed by the next value"
        elif self.confirm_days:
            out += f", confirmed by a value at least {self.confirm_days} days later"
        if self.confirm_days is not None:
            out += " that still meets it"
            if self.step_pct is not None:
                out += (f", each value up to it at most {self.step_pct:g} percent above the one "
                        "before")
        return out


RULES = [
    MarkerRule(
        "EGTM breast", ("CA 15-3", "CEA", "CA 27.29"), ("breast",), "progression", "previous", EGTM,
        "primary", "a significant increase (EGTM)",
        "confirm with a second specimen within a month", pct=25.0, needs_above_interval=True),
    MarkerRule(
        "PCWG3 PSA after decline", ("PSA",), PROSTATE, "progression", "nadir", PCWG3, "primary",
        "PSA progression (PCWG3)", "a second value at least 3 weeks later that still meets it",
        pct=25.0, absolute=2.0, unit="ng/mL", confirm_days=21, when="after a decline"),
    MarkerRule(
        "PCWG3 PSA no decline", ("PSA",), PROSTATE, "progression", "baseline", PCWG3, "primary",
        "PSA progression (PCWG3)", "nothing more: PCWG3's row for no decline states no "
        "confirmation", pct=25.0, absolute=2.0, unit="ng/mL", not_before_days=84,
        when="no decline"),
    MarkerRule(
        "GCIG CA-125 response", ("CA-125",), OVARIAN, "response", "baseline", GCIG, GCIG_READ,
        "CA-125 response (GCIG)", "a value at least 28 days later that still meets it, each value "
        "on the way no more than 10 percent above the one before; GCIG excludes samples after "
        "mouse antibodies and within 28 days of peritoneal or pleural interference, which the kit "
        "does not check", pct=50.0, unit="U/mL", confirm_days=28, baseline_days=14,
        baseline_at_least_uln=2.0, step_pct=10.0),
    MarkerRule(
        "GCIG CA-125 A", ("CA-125",), OVARIAN, "progression", "upper limit", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, raised and normalised)", "a second value at least 1 week later "
        "that still meets it; GCIG's sample exclusions are not checked", factor=2.0, unit="U/mL",
        confirm_days=7, when="raised, then normal", baseline_days=14),
    MarkerRule(
        "GCIG CA-125 B", ("CA-125",), OVARIAN, "progression", "nadir", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, raised and never normalised)", "a second value at least 1 week "
        "later that still meets it; GCIG's sample exclusions are not checked", factor=2.0,
        unit="U/mL", confirm_days=7, when="raised, never normal", baseline_days=14),
    MarkerRule(
        "GCIG CA-125 C", ("CA-125",), OVARIAN, "progression", "upper limit", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, normal before treatment)", "a second value at least 1 week "
        "later that still meets it; GCIG's sample exclusions are not checked", factor=2.0,
        unit="U/mL", confirm_days=7, when="normal before treatment", baseline_days=14),
    MarkerRule(
        "IMWG M-protein", ("M-protein",), MYELOMA, "progression", "nadir", IMWG, IMWG_READ,
        "progressive disease by the serum M-component (IMWG)", "the next assessment also meeting "
        "it (two consecutive assessments); urine, free light chain, marrow and imaging criteria "
        "are not read, and a response category needs urine and immunofixation results as well",
        pct=25.0, absolute=0.5, unit="g/dL", confirm_days=0, rise_alone=(5.0, 1.0)),
    MarkerRule(
        "ELN 3 months", ("BCR-ABL1",), CML, "milestone", None, ELN, "primary",
        "the ELN 2020 milestone at 3 months", "a value 1 to 3 months later also above 10 percent, "
        "for failure", absolute=10.0, unit="% IS", confirm_days=30, confirm_within_days=91,
        at_day=91, bands=((10.0, "optimal"), (None, "warning"))),
    MarkerRule(
        "ELN 6 months", ("BCR-ABL1",), CML, "milestone", None, ELN, "primary",
        "the ELN 2020 milestone at 6 months", "nothing more", unit="% IS", at_day=182,
        bands=((1.0, "optimal"), (10.0, "warning"), (None, "failure"))),
    MarkerRule(
        "ELN 12 months", ("BCR-ABL1",), CML, "milestone", None, ELN, "primary",
        "the ELN 2020 milestone at 12 months", "nothing more", unit="% IS", at_day=365,
        bands=((0.1, "optimal"), (1.0, "warning"), (None, "failure"))),
]

# PCWG3's inputs for a PSA doubling time (the regression itself is labs_kinetics' fit)
PSADT = {"analyte": "PSA", "cancers": PROSTATE, "values": 3, "at_least": 0.2, "unit": "ng/mL",
         "min_days": 56, "max_days": 365, "source": PCWG3, "read_in": "primary",
         "note": "the paper prints the minimum as 0.2 ng/dL; the kit reads it as 0.2 ng/mL, the "
                 "unit of every other PSA number in the paper",
         "asks": "PCWG3 also asks that the most recent values during androgen deprivation therapy "
                 "be included, which the kit does not check"}


def rules_for(cancer: str) -> list[MarkerRule]:
    """The marker rules whose source covers ``cancer``."""
    return [r for r in RULES if cancer in r.cancers]


def _days(a: str, b: str) -> int:
    return (date.fromisoformat(b) - date.fromisoformat(a)).days


def _at_least(a: float, b: float) -> bool:
    """a >= b, counting values equal but for float rounding as equal."""
    return a >= b or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)


def _num(x: float) -> str:
    return f"{x:.4g}"


def _p(file: PatientFile, p: dict | None) -> str:
    return f"{_num(p['value'])} {p['unit']} on {show_date(file, p['date'])}" if p else ""


def _in_unit(rule: MarkerRule, analyte: str, points: list[dict]) -> tuple[list[dict], str]:
    """The dated points in the rule's unit (converted as intake converts), or a reason."""
    from tumorkit.intake import labs_reference

    out = []
    for p in points:
        unit = str(p["unit"])
        try:
            _name, value, to, _known = labs_reference.canonical(analyte, p["value"], unit)
            high = p["high"] if finite(p["high"]) else None
            if high is not None:
                high = labs_reference.canonical(analyte, high, unit)[1]
        except (TypeError, ValueError):
            return [], (f"a value on {p['date']} is in {unit[:40] or 'no unit'}, which the "
                        f"reference table does not convert to {rule.unit}")
        if to != rule.unit:
            return [], f"a value on {p['date']} is in {to[:40] or 'no unit'}, not {rule.unit}"
        out.append({**p, "value": value, "unit": to, "high": high})
    return out, ""


def _start(file: PatientFile, latest: str) -> str | None:
    from tumorkit.workbench import labs_kinetics

    starts = [w["start"] for w in labs_kinetics.windows(file) if w["start"] <= latest]
    return starts[-1] if starts else None


def _baseline(rule: MarkerRule, points: list[dict], start: str) -> dict | None:
    from tumorkit.workbench import labs_kinetics

    limit = rule.baseline_days if rule.baseline_days is not None else labs_kinetics.BASELINE_DAYS
    before = [p for p in points if p["date"] <= start]
    return before[-1] if before and _days(before[-1]["date"], start) <= limit else None


def _when(rule: MarkerRule, base: dict, on: list[dict]) -> tuple[bool, str, str | None]:
    """(holds, why not, date after which values count) for the rule's condition."""
    if rule.when is None:
        return True, "", None
    if rule.when in ("after a decline", "no decline"):
        fell = next((p for p in on if p["value"] < base["value"]), None)
        if rule.when == "after a decline":
            return (fell is not None, "does not apply: no value has fallen below the baseline "
                                      "(the row for no decline applies)",
                    fell["date"] if fell else None)
        return (fell is None, f"does not apply: a value fell below the baseline on {fell['date']}"
                              " (the row after a decline applies)" if fell else "", None)
    uln = base["high"]
    if uln is None:
        return False, "the baseline has no upper limit of its interval to compare with", None
    raised = base["value"] > uln
    normal = next((p for p in on if p["high"] is not None and p["value"] <= p["high"]), None)
    if rule.when == "normal before treatment":
        return (not raised, "does not apply: the baseline was above the upper limit", None)
    if not raised:
        return False, "does not apply: the baseline was within its interval", None
    if rule.when == "raised, then normal":
        return (normal is not None, "does not apply: no value has come back within the interval",
                normal["date"] if normal else None)
    # ponytail: "never normal" is read over the whole course, so a rise before a later
    # normalisation drops out of this row; split the course at the normal value if that matters
    return (normal is None, f"does not apply: a value came back within the interval on "
                            f"{normal['date']}" if normal else "", None)


def _reference(rule: MarkerRule, v: dict, base: dict | None, before: list[dict]) -> dict | None:
    if rule.reference == "baseline":
        return {**base, "why": "the baseline: the last value on or before the start of treatment"}
    if rule.reference == "nadir":
        low = min(before, key=lambda p: p["value"])  # the earliest of equal values
        return {**low, "why": "the nadir: the lowest value from the baseline up to this one"}
    if v["high"] is None:
        return None
    return {"value": v["high"], "unit": v["unit"], "date": v["date"], "entry_id": v["entry_id"],
            "why": "the upper limit of this value's interval"}


def _meets(rule: MarkerRule, v: dict, ref: dict, base: dict | None) -> bool:
    x, r = v["value"], ref["value"]
    if rule.what == "response":
        return r > 0 and _at_least(r * (1 - rule.pct / 100), x)
    change, ok = x - r, True
    if rule.pct is not None:
        ok = ok and _at_least(change, r * rule.pct / 100)
    if rule.absolute is not None:
        ok = ok and _at_least(change, rule.absolute)
    if rule.factor is not None:
        ok = ok and _at_least(x, rule.factor * r)
    if rule.needs_above_interval:
        ok = ok and v["high"] is not None and x > v["high"]
    if rule.rise_alone and base is not None and _at_least(base["value"], rule.rise_alone[0]):
        ok = ok or _at_least(change, rule.rise_alone[1])
    return ok


def _confirm(rule: MarkerRule, i: int, on: list[dict], meets) -> tuple[str, dict | None]:
    """("confirmed", the value), ("pending", None) or ("broken", the value that broke it): a
    later value at least ``confirm_days`` after ``on[i]`` (and within ``confirm_within_days``)
    that still meets it, every value on the way meeting it too."""
    v = prev = on[i]
    for w in on[i + 1:]:
        d = _days(v["date"], w["date"])
        if rule.confirm_within_days is not None and d > rule.confirm_within_days:
            return "broken", w
        step = (rule.step_pct is not None and w["value"] > prev["value"] * (1 + rule.step_pct / 100)
                and not (w["high"] is not None and w["value"] <= w["high"]))
        if not meets(w) or step:
            return "broken", w
        if d > 0 and d >= rule.confirm_days:
            return "confirmed", w
        prev = w
    return "pending", None


def _against(file: PatientFile, v: dict, ref: dict) -> str:
    """A value against its reference, in words."""
    when = f" ({show_date(file, ref['date'])})" if ref["date"] != v["date"] else ""
    return f"{_p(file, v)} against {ref['why']}, {_num(ref['value'])} {v['unit']}{when}"


def _change(v: dict, ref: dict) -> float | None:
    return (v["value"] - ref["value"]) / ref["value"] * 100 if ref["value"] > 0 else None


def _row(rule, analyte, status, reason, **more) -> dict:
    return {"rule": rule, "analyte": analyte, "status": status, "reason": reason, "category": "",
            "reference": None, "values": [], "event_date": None, "change_pct": None,
            "start": None, "lowest_pct": None, "text": rule.text(), **more}


def _previous(file, rule, analyte, points) -> dict:
    """The rule on the latest two dated values, as ``labs._rises`` reads it."""
    if len(points) < 2:
        return _row(rule, analyte, "cannot be assessed",
                    f"{count(len(points), 'dated value', 'dated values')}: the rule compares two")
    before, after = points[-2], points[-1]
    if before["unit"] != after["unit"]:
        return _row(rule, analyte, "cannot be assessed", "the latest two values are in different "
                                                         "units")
    if before["value"] <= 0:
        return _row(rule, analyte, "cannot be assessed", "the previous value is not above zero")
    pct = (after["value"] - before["value"]) / before["value"] * 100
    ref = {**before, "why": "the previous dated value"}
    met = pct >= rule.pct and (not rule.needs_above_interval or after["flag"] == "high")
    reason = (f"the latest value is {pct:+.0f} percent from the previous one"
              + ("" if after["flag"] == "high" or not rule.needs_above_interval
                 else ", and not above its interval"))
    return _row(rule, analyte, "met, not confirmed" if met else "not met",
                f"{reason}; the rule asks: {rule.asks}" if met else reason, reference=ref,
                values=[after], event_date=after["date"] if met else None, change_pct=pct)


def _milestone(file, rule, analyte, points, start) -> dict:
    target = date.fromordinal(date.fromisoformat(start).toordinal() + rule.at_day).isoformat()
    near = [p for p in points if p["date"] > start and abs(_days(target, p["date"])) <= ELN_WINDOW]
    if not near:
        return _row(rule, analyte, "cannot be assessed",
                    f"no value within {ELN_WINDOW} days of day {rule.at_day} after the start of "
                    f"treatment on {show_date(file, start)} ({ELN_SAMPLE.kind})", start=start)
    v = min(near, key=lambda p: abs(_days(target, p["date"])))  # the earlier of two as near
    x = v["value"]
    category = next(c for upper, c in rule.bands if upper is None or _at_least(upper, x))
    note, values = "", [v]
    if rule.absolute is not None and x > rule.absolute:
        i = points.index(v)
        state, w = _confirm(rule, i, points, lambda p: p["value"] > rule.absolute)
        if state == "confirmed":
            category, values = "failure", [v, w]
            note = f"; confirmed above {rule.absolute:g} by {_p(file, w)}"
        else:
            note = (f"; failure if a value {rule.confirm_days} to {rule.confirm_within_days} "
                    f"days later is also above {rule.absolute:g}"
                    + (f" ({_p(file, w)} is not)" if w else " (none yet)"))
    met = category == "optimal"
    return _row(rule, analyte, "met and confirmed" if met else "not met",
                f"{_p(file, v)}, day {_days(start, v['date'])} after the start: {category} by "
                f"{rule.says}{note}", category=category, values=values, event_date=v["date"],
                start=start)


def _assess(file: PatientFile, rule: MarkerRule, analyte: str, points: list[dict]) -> dict:
    if rule.reference == "previous":
        return _previous(file, rule, analyte, points)
    points, why = _in_unit(rule, analyte, points)
    if why:
        return _row(rule, analyte, "cannot be assessed", why)
    start = _start(file, points[-1]["date"])
    if start is None:
        return _row(rule, analyte, "cannot be assessed", "no dated treatment starts on or before "
                    "the latest value: the rule counts from the start of treatment")
    if rule.what == "milestone":
        return _milestone(file, rule, analyte, points, start)
    base = _baseline(rule, points, start)
    on = [p for p in points if p["date"] > start]
    if base is None:
        from tumorkit.workbench import labs_kinetics

        days = rule.baseline_days if rule.baseline_days is not None else \
            f"{labs_kinetics.BASELINE_DAYS} (placeholder)"
        return _row(rule, analyte, "cannot be assessed",
                    f"no baseline: no value in the {days} days up to the start of treatment on "
                    f"{show_date(file, start)}", start=start)
    lowest = min(on, key=lambda p: p["value"]) if on else None
    more = {"start": start, "lowest_pct": _change(lowest, base) if lowest and base["value"] > 0
            else None}
    if rule.baseline_at_least_uln and not (
            base["high"] is not None
            and _at_least(base["value"], rule.baseline_at_least_uln * base["high"])):
        return _row(rule, analyte, "cannot be assessed",
                    f"the baseline, {_p(file, base)}, is not at least "
                    f"{rule.baseline_at_least_uln:g} times an upper limit"
                    + ("" if base["high"] is not None else " (none stated)"), **more)
    holds, why, after = _when(rule, base, on)
    if not holds:
        return _row(rule, analyte, "cannot be assessed", why, **more)
    wait = rule.not_before_days or 0
    eligible = [i for i, p in enumerate(on)
                if (after is None or p["date"] > after) and _days(start, p["date"]) >= wait]
    if not eligible:
        since = (f" from day {wait} after the start" if wait else " after the start") + (
            f" and after {show_date(file, after)}" if after else "")
        return _row(rule, analyte, "not met", f"no value{since} yet", **more)
    broken = None
    for i in eligible:
        v = on[i]
        ref = _reference(rule, v, base, [base, *on[:i]])
        if ref is None or not _meets(rule, v, ref, base):
            continue
        state, w = ("confirmed", None) if rule.confirm_days is None else _confirm(
            rule, i, on, lambda p, ref=ref: _meets(rule, p, ref, base))
        if state == "broken":
            broken = broken or (v, w)
            continue
        said = _against(file, v, ref)
        if state == "confirmed":
            tail = f"; confirmed by {_p(file, w)}" if w else ""
            return _row(rule, analyte, "met and confirmed", said + tail, reference=ref,
                        values=[v] + ([w] if w else []), event_date=v["date"],
                        change_pct=_change(v, ref), **more)
        return _row(rule, analyte, "met, not confirmed", f"{said}; the rule asks: {rule.asks}",
                    reference=ref, values=[v], event_date=v["date"], change_pct=_change(v, ref),
                    **more)
    v = on[eligible[-1]]
    ref = _reference(rule, v, base, [base, *on[:eligible[-1]]])
    if ref is None:
        return _row(rule, analyte, "cannot be assessed",
                    f"{_p(file, v)} has no upper limit of its interval to compare with", **more)
    reason = f"the latest value, {_against(file, v, ref)}, does not meet it"
    if broken:
        b, w = broken
        reason += f"; {_p(file, b)} met it, and {_p(file, w)} did not confirm it"
    return _row(rule, analyte, "not met", reason, reference=ref, values=[v],
                change_pct=_change(v, ref), **more)


def assess(file: PatientFile) -> list[dict]:
    """Each rule of the file's cancer on each of its analytes with a dated value (a rule with
    none gets one row saying so): ``status`` (one of ``STATUSES``) and ``reason``; ``category``
    for a milestone; the ``reference`` point with ``why`` it is the reference; the ``values``
    compared, with their entry ids; ``event_date``, the date the rule gives the event (the first
    value that meets it); ``change_pct`` against the reference; ``start`` of treatment;
    ``lowest_pct``, the lowest value on treatment against the baseline; ``text``, the rule in
    plain words."""
    from tumorkit.workbench import labs

    series = labs.series(file)
    out = []
    for rule in rules_for(file.cancer):
        present = [a for a in rule.analytes if any(p["date"] for p in series.get(a, []))]
        if not present:
            out.append(_row(rule, " or ".join(rule.analytes), "cannot be assessed",
                            f"no dated {' or '.join(rule.analytes)} value in this file"))
        for a in present:
            out.append(_assess(file, rule, a, [p for p in series[a] if p["date"]]))
    return out


def doubling_inputs(file: PatientFile) -> dict | None:
    """Whether the latest PSA values meet PCWG3's inputs for a doubling time (``PSADT``): the
    latest consecutive values of at least 0.2 ng/mL, first to last within 12 months, at least 3
    of them over at least 8 weeks. ``fit`` is ``labs_kinetics``' log-linear fit of those values
    (a model inference). None for a file whose cancer the rule does not cover."""
    from tumorkit.workbench import labs, labs_kinetics

    s = PSADT
    if file.cancer not in s["cancers"]:
        return None
    dated = [p for p in labs.series(file).get(s["analyte"], []) if p["date"]]
    rule = MarkerRule("PCWG3 PSADT inputs", (s["analyte"],), s["cancers"], "progression", None,
                      s["source"], s["read_in"], "", "", unit=s["unit"])
    points, why = _in_unit(rule, s["analyte"], dated)
    run = []
    for p in reversed(points):
        if p["value"] < s["at_least"] or (run and _days(p["date"], run[-1]["date"])
                                          > s["max_days"]):
            break
        run.insert(0, p)
    span = _days(run[0]["date"], run[-1]["date"]) if run else 0
    if why:
        reason = why
    elif len(run) < s["values"]:
        reason = (f"{count(len(run), 'consecutive value', 'consecutive values')} of at least "
                  f"{s['at_least']:g} {s['unit']} within {s['max_days']} days end at the latest; "
                  f"PCWG3 asks for at least {s['values']}")
    elif span < s["min_days"]:
        reason = f"they span {span} days; PCWG3 asks for at least {s['min_days']} (8 weeks)"
    else:
        reason = ""
    fit = labs_kinetics.summary(run)["fit"] if run and not reason else None
    return {"meets": not reason, "reason": reason, "values": run, "days": span, "fit": fit,
            "source": s["source"], "read_in": s["read_in"], "note": s["note"], "asks": s["asks"],
            "evidence": OBSERVED, "fit_evidence": INFERENCE}


def key(row: dict) -> str:
    return f"labs:{row['analyte']}:marker:{row['rule'].name}"


def read_text(rule: MarkerRule) -> str:
    """Where the rule was read, in words."""
    if rule.read_in == "primary":
        return "read in the primary source"
    return f"read in a secondary source ({rule.read_in.removeprefix('secondary: ')})"


def _shown(row: dict) -> bool:
    """A row that becomes a finding: a rule met, or a milestone read (EGTM keeps its rise key)."""
    r = row["rule"]
    return r.reference != "previous" and (row["status"] in MET or bool(row["category"]))


def findings_and_alerts(file: PatientFile) -> tuple[list, list]:
    """The findings ``labs:<analyte>:marker:<rule name>`` (observed) and their alerts: a rule met
    (for a milestone: a category other than optimal), consequence 2, trust strong when confirmed
    as the rule asks and moderate when not yet."""
    from tumorkit.model import Alert, Finding

    findings, alerts = [], []
    for row in assess(file):
        if not _shown(row):
            continue
        r, v = row["rule"], row["values"][0]
        text = (f"{row['analyte']}, {r.says} by the marker rule: {row['status']} "
                f"({row['reason']}).") if r.what != "milestone" else \
            f"{row['analyte']}, by the marker rule: {row['reason']}."
        findings.append(Finding(
            key(row), text, OBSERVED, "labs", tuple(p["entry_id"] for p in row["values"]),
            {"value": row["change_pct"] if r.what != "milestone" else v["value"],
             "unit": "percent" if r.what != "milestone" else v["unit"], "status": row["status"],
             "category": row["category"], "rule": r.text(), "source": r.source.cite,
             "read_in": r.read_in}))
        pending = row["status"] == "met, not confirmed" or (
            r.what == "milestone" and r.absolute is not None and v["value"] > r.absolute
            and row["category"] != "failure")
        if r.what == "milestone" and row["category"] == "optimal":
            continue
        why = (f"Not yet confirmed as the rule asks: {r.asks}." if pending else
               "Recorded values against a published marker rule"
               + (", confirmed as the rule asks." if r.confirm_days is not None else "."))
        alerts.append(Alert(
            f"{row['analyte']} {_num(v['value'])} {v['unit']}: "
            + (f"{row['category']} by {r.says}" if r.what == "milestone"
               else f"{r.says} {row['status']}") + " by the marker rule, not a radiological "
                                                   "finding",
            OBSERVED, r.text(), r.source, row["event_date"], "moderate" if pending else "strong",
            f"{why} R{read_text(r)[1:]}.", 2, ("labs", v["entry_id"]), key(row)))
    return findings, alerts


def methods() -> list[dict]:
    """One row per marker rule other than EGTM (``labs.methods`` keeps its row), with its source,
    cancers and where it was read; then the PSA doubling-time inputs and the kit's choices."""
    out = [{"rule": f"{r.name}: {r.text()} ({r.says}; {read_text(r)})", "source": r.source,
            "status": IMPLEMENTED,
            "applies_to": f"{', '.join(r.analytes)}; files whose cancer is {', '.join(r.cancers)}"}
           for r in RULES if r.reference != "previous"]
    s = PSADT
    out += [{"rule": f"PCWG3 PSA doubling time inputs: at least {s['values']} consecutive values "
                     f"of at least {s['at_least']:g} {s['unit']}, first to last {s['min_days']} "
                     f"to {s['max_days']} days ({s['note']}; read in the primary source)",
             "source": s["source"], "status": IMPLEMENTED,
             "applies_to": f"PSA; files whose cancer is {', '.join(s['cancers'])}"},
            {"rule": "marker rules: the start of treatment they count from", "source": START_SOURCE,
             "status": IMPLEMENTED, "applies_to": "every marker rule but EGTM's"},
            {"rule": "ELN milestones: which value is the 3-, 6- or 12-month value",
             "source": ELN_SAMPLE, "status": IMPLEMENTED, "applies_to": "BCR-ABL1"}]
    return out
