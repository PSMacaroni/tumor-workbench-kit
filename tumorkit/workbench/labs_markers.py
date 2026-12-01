"""Tumour-marker rules as data: one general rule, and the published criteria written in it.

A ``MarkerRule`` says what a marker value is compared with (the previous value, the nadir, the
baseline before treatment, the upper limit of the interval), by how much (a percent, a multiple,
an absolute amount in a stated unit), from when (a time after the start of a line before which
a value does not count) and how it is confirmed (a later value, at least so many days later, that
still meets it). Each rule applies only to files of the cancers its source covers, and says where
it was read (``read_in``). A rule met is an observed fact: recorded values against a published
threshold, "by the marker rule". It is not a radiological finding, and nothing here says the
disease progressed or responded, or what to do.

Rules other than EGTM count from the start of a line of therapy (``labs_kinetics.line_starts``,
from the treatment workbench's lines). Each line is a window of its own, from its start to the
next line's start, with the last value on or before its start as the pretreatment value. The
first event a rule finds in a window is reported, and a later value never unsays it. Standard
library only.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from datetime import date, timedelta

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

STATUSES = ("met and confirmed", "met, not confirmed", "met", "not met", "cannot be assessed")
MET = STATUSES[:3]  # "met": the criteria state no confirmation, so one value meets them
NO_CONFIRMATION = "the criteria state no confirmation"

PROSTATE = ("prostate", "prostate cancer", "prostate adenocarcinoma",
            "castration-resistant prostate cancer", "prostate cancer (castration-resistant)",
            "crpc", "mcrpc", "nmcrpc")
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
                          "text")
GCIG = Source(GUIDELINE, "GCIG CA-125 criteria, criteria read in a secondary source: Appendix C of "
                         "ClinicalTrials.gov protocol NCT05041257 (IMGN853-0419 v2.0, 2021), which "
                         "reproduces them and cites Rustin et al. 2004; the GCIG paper is Rustin "
                         "et al., Int J Gynecol Cancer 2011;21(2):419-423, "
                         "doi:10.1097/IGC.0b013e3182070f17, not read")
IMWG = Source(GUIDELINE, "IMWG 2016 criteria (Kumar S et al., Lancet Oncol 2016;17:e328-e346), "
                         "progressive disease by the serum M-protein; criteria read in a secondary "
                         "source: the International Myeloma Foundation's page of the IMWG "
                         "criteria (its table is the 2006 one, Durie et al., Leukemia "
                         "2006;20:1467-1473); the 2016 paper itself not read")
ELN = Source(GUIDELINE, "ELN 2020: Hochhaus et al., Leukemia 2020;34:966-984, "
                        "doi:10.1038/s41375-020-0776-2, Table 4")
PCWG3_READ = ("primary: the text of Scher et al. 2016 on PMC (PMC4872347), Tables 3 and 5 and the "
              "PSA doubling time paragraph, read 2026-11-16 through a text fetch of the page")
GCIG_READ = ("secondary: the GCIG CA-125 criteria as reproduced in Appendix C of a "
             "ClinicalTrials.gov protocol (NCT05041257, protocol IMGN853-0419 v2.0, 2021), read "
             "2026-11-16; the 2011 paper is paywalled and no GCIG-hosted page loaded")
IMWG_READ = ("secondary: the International Myeloma Foundation's page of the IMWG criteria "
             "(myeloma.org; its table is the 2006 one, printed with >), read 2026-11-16, and the "
             "2016 wording as the kit's lead quotes Kumar et al. 2016; the 2016 paper not read")
START_SOURCE = Source(PLACEHOLDER, "a marker rule counts from the start of each line of therapy "
                                   "as the treatment workbench reconstructs the lines, up to the "
                                   "next line's start; the last value on or before the start is "
                                   "the pretreatment value, however long before (across an "
                                   "earlier line with no value, say), and each row gives its "
                                   "date and age: the kit's reading, a placeholder")
ELN_WINDOW = 30
ELN_SAMPLE = Source(PLACEHOLDER, "the 3-, 6- and 12-month value is the one nearest day 91, 182 or "
                                 "365 after the line's start, within 30 days (the earlier of two "
                                 "as near); and ELN's 'confirmed within 1-3 months' is read as a "
                                 "value 30 to 91 days later, every value on the way also above 10 "
                                 "percent (a value under 30 days later neither confirms nor "
                                 "breaks it unless it is 10 percent or less): the kit's reading, "
                                 "a placeholder")
REFERENCES = ("previous", "nadir", "baseline", "upper limit")
WHATS = ("progression", "response", "milestone")
# a condition on the course before the value compared; each is read in ``_holds``
WHEN = {"after a decline": "after a value below the baseline",
        "no decline": "with no value below the baseline before it",
        "raised, then normal": "the baseline above the upper limit and a value within it since",
        "raised, never normal": "the baseline above the upper limit and no value within it since",
        "normal before treatment": "the baseline within its interval"}


@dataclass(frozen=True)
class MarkerRule:
    """One published marker criterion as data. A field the rule does not use is None.

    ``pct`` is a rise over the reference in percent (a fall, for a response); ``factor`` a
    multiple of the reference; ``absolute`` an amount above the reference in ``unit`` (for a
    milestone: the value above which ``confirm_days`` applies). ``rise_alone`` is (lowest,
    amount): when the reference is ``lowest`` or more, a rise of ``amount`` over it is enough by
    itself. ``step_pct``: each value from the event to its confirmation at most this percent above
    the one before (outside the interval). A milestone reads the value nearest ``at_day`` after
    the start against ``bands``, ((upper limit, category), ...), the last limit None. ``scope``:
    what the criteria's population is and the record cannot show."""
    name: str            # short, goes into the keys
    analytes: tuple
    cancers: tuple       # every name a file may use for the cancers the source covers
    what: str            # progression, response or milestone
    reference: str | None  # previous, nadir, baseline or upper limit
    source: Source
    read_in: str         # "primary: " or "secondary: ", and where
    says: str            # the criteria's own name for the event
    asks: str            # what the criteria still require before it counts, the criteria speaking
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
    scope: str | None = None
    scope_names: tuple = ()  # file cancer names that already state the scope: no scope clause
    reading: str | None = None  # where the kit reads the criteria's words one way, in its words

    def text(self, cancer: str = "") -> str:
        """The rule in plain words, for a file of ``cancer``."""
        tail = (f" ({self.scope})" if self.scope and not covers(self.scope_names, cancer)
                else "") + (
            f"; the kit's reading: {self.reading}" if self.reading else "")
        return self._text() + tail

    def _text(self) -> str:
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
            return (f"the value nearest day {self.at_day} after the line's start (within "
                    f"{ELN_WINDOW} days): {', '.join(parts)}{confirm}")
        if self.reference == "previous":
            above = ", the new value above its reference interval" if self.needs_above_interval \
                else ""
            return f"a rise of {self.pct:g} percent or more over the previous value{above}"
        ref = {"nadir": "the nadir (the lowest value from the baseline on)",
               "baseline": "the baseline before the line",
               "upper limit": "the upper limit of its interval"}[self.reference]
        if self.what == "response":
            out = f"a value at least {self.pct:g} percent below {ref}"
        else:
            amounts = [f"{self.pct:g} percent" if self.pct is not None else "",
                       f"{self.absolute:g}{unit}" if self.absolute is not None else ""]
            out = (f"a value at least {self.factor:g} times {ref}" if self.factor is not None
                   else f"a value at least {' and '.join(a for a in amounts if a)} above {ref}")
        if self.rise_alone:
            out += (f", or a rise of at least {self.rise_alone[1]:g}{unit} when the nadir was "
                    f"{self.rise_alone[0]:g}{unit} or more")
        if self.when:
            out += f", {WHEN[self.when]}"
        if self.baseline_at_least_uln:
            out += f", the baseline at least {self.baseline_at_least_uln:g} times the upper limit"
        if self.baseline_days:
            out += f", the baseline at most {self.baseline_days} days before the start"
        if self.not_before_days:
            out += (f", counted after {self.not_before_days // 7} weeks ({self.not_before_days} "
                    "days) from the start")
        if self.confirm_days == 0:
            out += ", confirmed by the next value"
        elif self.confirm_days:
            out += f", confirmed by a value at least {self.confirm_days} days later"
        if self.confirm_days is not None:
            out += " that still meets it"
            if self.step_pct is not None:
                out += (f", each value up to it at most {self.step_pct:g} percent above the one "
                        "before")
        else:
            out += f"; {NO_CONFIRMATION}"
        return out


CRPC = ("castration-resistant prostate cancer", "prostate cancer (castration-resistant)", "crpc",
        "mcrpc", "nmcrpc")
PCWG3_SCOPE = ("PCWG3 is the criteria of trials in castration-resistant prostate cancer; the "
               "record does not say whether the disease is castration-resistant")
GCIG_EXCLUDES = ("GCIG also leaves out samples taken after mouse antibodies or within 28 days of "
                 "medical or surgical interference with the peritoneum or pleura, which the kit "
                 "does not check")

RULES = [
    MarkerRule(
        "EGTM breast", ("CA 15-3", "CEA", "CA 27.29"), ("breast",), "progression", "previous", EGTM,
        "primary: Molina et al., Tumour Biol 2005;26:281-293, full text (the LMU Munich repository "
        "copy), read 2026-11-16", "a significant increase (EGTM)",
        "EGTM asks for a second specimen within a month to confirm a rise", pct=25.0,
        needs_above_interval=True),
    MarkerRule(
        "PCWG3 PSA after decline", ("PSA",), PROSTATE, "progression", "nadir", PCWG3, PCWG3_READ,
        "PSA progression (PCWG3, criteria of trials in castration-resistant prostate cancer)",
        "PCWG3 asks for a second value at least 3 weeks later that still meets it", pct=25.0,
        absolute=2.0, unit="ng/mL", confirm_days=21, when="after a decline", scope=PCWG3_SCOPE,
        scope_names=CRPC),
    MarkerRule(
        "PCWG3 PSA no decline", ("PSA",), PROSTATE, "progression", "baseline", PCWG3, PCWG3_READ,
        "PSA progression (PCWG3, criteria of trials in castration-resistant prostate cancer)",
        "PCWG3's row for no decline states no confirmation", pct=25.0, absolute=2.0, unit="ng/mL",
        not_before_days=84, when="no decline", scope=PCWG3_SCOPE, scope_names=CRPC),
    MarkerRule(
        "GCIG CA-125 response", ("CA-125",), OVARIAN, "response", "baseline", GCIG, GCIG_READ,
        "CA-125 response (GCIG)", "GCIG asks for a value at least 28 days later that still meets "
        "it, each value on the way no more than 10 percent above the one before; " + GCIG_EXCLUDES,
        pct=50.0, unit="U/mL", confirm_days=28, baseline_days=14, baseline_at_least_uln=2.0,
        step_pct=10.0),
    MarkerRule(
        "GCIG CA-125 A", ("CA-125",), OVARIAN, "progression", "upper limit", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, raised and normalised)", "GCIG asks for a second value at "
        "least 1 week later that still meets it; " + GCIG_EXCLUDES, factor=2.0, unit="U/mL",
        confirm_days=7, when="raised, then normal"),
    MarkerRule(
        "GCIG CA-125 B", ("CA-125",), OVARIAN, "progression", "nadir", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, raised and never normalised)", "GCIG asks for a second value "
        "at least 1 week later that still meets it; " + GCIG_EXCLUDES, factor=2.0, unit="U/mL",
        confirm_days=7, when="raised, never normal"),
    MarkerRule(
        "GCIG CA-125 C", ("CA-125",), OVARIAN, "progression", "upper limit", GCIG, GCIG_READ,
        "CA-125 progression (GCIG, normal before treatment)", "GCIG asks for a second value at "
        "least 1 week later that still meets it; " + GCIG_EXCLUDES, factor=2.0, unit="U/mL",
        confirm_days=7, when="normal before treatment"),
    MarkerRule(
        "IMWG M-protein", ("M-protein",), MYELOMA, "progression", "nadir", IMWG, IMWG_READ,
        "progressive disease by the serum M-protein (IMWG 2016)", "IMWG asks for two consecutive "
        "assessments (the next one also meeting it); its urine, free light chain, marrow and "
        "imaging criteria are not read by the kit, and a response category also needs urine and "
        "immunofixation results", pct=25.0, absolute=0.5, unit="g/dL", confirm_days=0,
        rise_alone=(5.0, 1.0),
        reading="IMWG 2016 measures from the lowest confirmed response value, and the kit takes "
                "the lowest value from the baseline on, confirmed or not. IMWG 2016 lists the "
                "1 g/dL clause under the 25 percent lead-in, and the kit reads it as a path of "
                "its own"),
    MarkerRule(
        "ELN 3 months", ("BCR-ABL1",), CML, "milestone", None, ELN,
        "primary: Hochhaus et al. 2020, Table 4, from the Europe PMC full text of PMC7214240, "
        "read 2026-11-16", "the ELN 2020 milestone at 3 months", "ELN counts a value above 10 "
        "percent as failure when a value 1 to 3 months later is also above 10 percent",
        absolute=10.0, unit="% IS", confirm_days=30, confirm_within_days=91, at_day=91,
        bands=((10.0, "optimal"), (None, "warning"))),
    MarkerRule(
        "ELN 6 months", ("BCR-ABL1",), CML, "milestone", None, ELN,
        "primary: Hochhaus et al. 2020, Table 4, from the Europe PMC full text of PMC7214240, "
        "read 2026-11-16", "the ELN 2020 milestone at 6 months", "ELN's 6-month milestone states "
        "no confirmation", unit="% IS", at_day=182,
        bands=((1.0, "optimal"), (10.0, "warning"), (None, "failure"))),
    MarkerRule(
        "ELN 12 months", ("BCR-ABL1",), CML, "milestone", None, ELN,
        "primary: Hochhaus et al. 2020, Table 4, from the Europe PMC full text of PMC7214240, "
        "read 2026-11-16", "the ELN 2020 milestone at 12 months", "ELN's 12-month milestone "
        "states no confirmation", unit="% IS", at_day=365,
        bands=((0.1, "optimal"), (1.0, "warning"), (None, "failure"))),
]

# PCWG3's inputs for a PSA doubling time (the regression itself is labs_kinetics' fit)
PSADT = {"analyte": "PSA", "cancers": PROSTATE, "values": 3, "at_least": 0.2, "unit": "ng/mL",
         "min_days": 56, "max_days": 365, "source": PCWG3, "read_in": PCWG3_READ,
         "note": "the paper prints the minimum as 0.2 ng/dL; the kit reads it as 0.2 ng/mL, the "
                 "unit of every other PSA number in the paper",
         "asks": "PCWG3 also asks that the most recent values during androgen deprivation therapy "
                 "be included, which the kit does not check"}


def _plain(name) -> str:
    """A cancer's name compared without case, brackets, hyphens or extra spaces."""
    return " ".join(re.sub(r"[()\[\]-]", " ", name.lower()).split()) if isinstance(name, str) \
        else ""


def covers(names, cancer) -> bool:
    """Whether ``cancer`` is one of ``names``, compared by ``_plain`` (the one name match for
    the marker rules and ``labs.rise_rules_for``)."""
    return _plain(cancer) in {_plain(n) for n in names}


def rules_for(cancer: str) -> list[MarkerRule]:
    """The marker rules whose source covers ``cancer`` (names compared by ``_plain``)."""
    return [r for r in RULES if covers(r.cancers, cancer)]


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
            high = p["high"]
            if high is not None:
                high = labs_reference.canonical(analyte, high, unit)[1]
        except (TypeError, ValueError, OverflowError):
            return [], (f"a value on {p['date']} is in {unit[:40] or 'no unit'}, which the "
                        f"reference table does not convert to {rule.unit}")
        if to != rule.unit:
            return [], f"a value on {p['date']} is in {to[:40] or 'no unit'}, not {rule.unit}"
        if not (finite(value) and (high is None or finite(high))):
            return [], f"a value on {p['date']} is too large once converted to {rule.unit}"
        out.append({**p, "value": value, "unit": to, "high": high})
    return out, ""


def _baseline(rule: MarkerRule, points: list[dict], start: str) -> dict | None:
    """The last value on or before the start (within ``baseline_days`` when the rule says)."""
    before = [p for p in points if p["date"] <= start]
    if not before or (rule.baseline_days is not None
                      and _days(before[-1]["date"], start) > rule.baseline_days):
        return None
    return before[-1]


def _holds(rule: MarkerRule, fell: dict | None, normal: dict | None) -> str:
    """"" when the rule's condition holds on the values before the one compared, else why not."""
    if rule.when == "after a decline" and fell is None:
        return "does not apply: no value has fallen below the baseline (the row for no decline " \
               "applies)"
    if rule.when == "no decline" and fell is not None:
        return (f"does not apply: a value fell below the baseline on {fell['date']} before any "
                "value met the rule (the row after a decline applies)")
    if rule.when == "raised, then normal" and normal is None:
        return "does not apply: no value has come back within the interval"
    if rule.when == "raised, never normal" and normal is not None:
        return (f"does not apply: a value came back within the interval on {normal['date']} "
                "before any value met the rule")
    return ""


def _reference(rule: MarkerRule, v: dict, base: dict, lowest: dict) -> dict | None:
    if rule.reference == "baseline":
        return {**base, "why": "the baseline: the last value on or before the line's start"}
    if rule.reference == "nadir":
        return {**lowest, "why": "the nadir: the lowest value from the baseline up to this one"}
    if v["high"] is None:
        return None
    return {"value": v["high"], "unit": v["unit"], "date": v["date"], "entry_id": v["entry_id"],
            "why": "the upper limit of this value's interval"}


def _meets(rule: MarkerRule, v: dict, ref: dict) -> bool:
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
    if rule.rise_alone and _at_least(r, rule.rise_alone[0]):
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
            "start": None, "latest": True, "lowest_pct": None, "baseline": None,
            "confirmation": "", "broken_by": None, "text": rule.text(), **more}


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
                f"{reason}; {rule.asks}" if met else reason, reference=ref,
                values=[after], event_date=after["date"] if met else None, change_pct=pct)


def _milestone(file, rule, analyte, on, start, more) -> dict:
    target = (date.fromisoformat(start) + timedelta(days=rule.at_day)).isoformat()
    near = [i for i, p in enumerate(on) if abs(_days(target, p["date"])) <= ELN_WINDOW]
    if not near:
        return _row(rule, analyte, "cannot be assessed",
                    f"no value within {ELN_WINDOW} days of day {rule.at_day} after the line's "
                    f"start on {show_date(file, start)} ({ELN_SAMPLE.kind})", **more)
    i = min(near, key=lambda j: abs(_days(target, on[j]["date"])))  # the earlier of two as near
    v = on[i]
    x = v["value"]
    category = next(c for upper, c in rule.bands if upper is None or _at_least(upper, x))
    note, values, state, w = f"; {NO_CONFIRMATION}", [v], "", None
    if rule.absolute is not None and x > rule.absolute:
        state, w = _confirm(rule, i, on, lambda p: p["value"] > rule.absolute)
        if state == "confirmed":
            category, values = "failure", [v, w]
            note = f"; confirmed above {rule.absolute:g} {rule.unit} by {_p(file, w)}"
        elif state == "broken":
            d, limit = _days(v["date"], w["date"]), f"{rule.absolute:g} {rule.unit}"
            cause = (f"is {d} days later, after the {rule.confirm_days} to "
                     f"{rule.confirm_within_days} day window" if d > rule.confirm_within_days
                     else f"is not above {limit}, {count(d, 'day', 'days')} later")
            note = f"; not confirmed as failure: {_p(file, w)} {cause}"
        else:
            note = (f"; failure if a value {rule.confirm_days} to {rule.confirm_within_days} "
                    f"days later is also above {rule.absolute:g} {rule.unit} (none yet)")
    return _row(rule, analyte, "met" if category == "optimal" else "not met",
                f"{_p(file, v)}, day {_days(start, v['date'])} after the line's start: {category} "
                f"by {rule.says}{note}", category=category, values=values, event_date=v["date"],
                confirmation=state, broken_by=w if state == "broken" else None, **more)


def _window(file, rule, analyte, points, start, latest) -> dict:
    """The rule on one line's window: the values after ``start`` in ``points`` (already cut at
    the next line's start), against the pretreatment value."""
    on = [p for p in points if p["date"] > start]
    more = {"start": start, "latest": latest}
    if rule.what == "milestone":
        return _milestone(file, rule, analyte, on, start, more)
    base = _baseline(rule, points, start)
    if base is None:
        within = f" in the {rule.baseline_days} days up to" if rule.baseline_days else \
            " on or before"
        return _row(rule, analyte, "cannot be assessed",
                    f"no baseline: no value{within} the line's start on {show_date(file, start)}",
                    **more)
    more["baseline"] = base
    if not on:
        return _row(rule, analyte, "not met", "no value after the line's start to compare yet",
                    **more)
    lowest_on = min(on, key=lambda p: p["value"])
    more["lowest_pct"] = _change(lowest_on, base) if lowest_on and base["value"] > 0 else None
    raised = None if base["high"] is None else base["value"] > base["high"]
    if rule.baseline_at_least_uln and not (
            base["high"] is not None
            and _at_least(base["value"], rule.baseline_at_least_uln * base["high"])):
        return _row(rule, analyte, "cannot be assessed",
                    f"the baseline, {_p(file, base)}, is not at least "
                    f"{rule.baseline_at_least_uln:g} times an upper limit"
                    + ("" if base["high"] is not None else " (none stated)"), **more)
    if rule.when in ("raised, then normal", "raised, never normal", "normal before treatment"):
        if raised is None:
            return _row(rule, analyte, "cannot be assessed", "the baseline has no upper limit "
                        "of its interval to compare with", **more)
        if raised == (rule.when == "normal before treatment"):
            return _row(rule, analyte, "cannot be assessed", "does not apply: the baseline was "
                        + ("above the upper limit" if raised else "within its interval"), **more)
    wait = rule.not_before_days or 0
    lowest, fell, normal = base, None, None   # running state over the values before each one
    last = broken = None
    held = False
    for i, v in enumerate(on):
        why = _holds(rule, fell, normal)
        ref = _reference(rule, v, base, lowest) if not why and _days(start, v["date"]) > wait \
            else None
        if ref is not None:
            held, last = True, (v, ref)
            if _meets(rule, v, ref):
                said = _against(file, v, ref)
                found = {"reference": ref, "event_date": v["date"], "change_pct": _change(v, ref)}
                if rule.confirm_days is None:
                    return _row(rule, analyte, "met", f"{said}; {NO_CONFIRMATION}", values=[v],
                                **found, **more)
                state, w = _confirm(rule, i, on, lambda p, ref=ref: _meets(rule, p, ref))
                if state == "confirmed":
                    return _row(rule, analyte, "met and confirmed",
                                f"{said}; confirmed by {_p(file, w)}", values=[v, w], **found,
                                **more)
                if state == "pending":
                    return _row(rule, analyte, "met, not confirmed", f"{said}; {rule.asks}",
                                values=[v], **found, **more)
                broken = broken or (v, w)
        if v["value"] < base["value"] and fell is None:
            fell = v
        if normal is None and v["high"] is not None and v["value"] <= v["high"]:
            normal = v
        if v["value"] < lowest["value"]:
            lowest = v
    why = _holds(rule, fell, normal)
    if why and not held:
        return _row(rule, analyte, "cannot be assessed", why, **more)
    if last is None:
        since = (f" after {wait // 7} weeks from the line's start" if wait
                 else f" after the first value below the baseline ({show_date(file, fell['date'])})"
                 if rule.when == "after a decline" and fell
                 else f" after the first value back within the interval "
                      f"({show_date(file, normal['date'])})"
                 if rule.when == "raised, then normal" and normal else " after the line's start")
        return _row(rule, analyte, "not met", f"no value{since} to compare yet", **more)
    v, ref = last
    reason = f"the latest value compared, {_against(file, v, ref)}, does not meet it"
    if broken:
        b, w = broken
        reason += f"; {_p(file, b)} met it, and {_p(file, w)} did not confirm it"
    return _row(rule, analyte, "not met", reason, reference=ref, values=[v],
                change_pct=_change(v, ref), **more)


def _assess(file, rule, analyte, points, starts, no_start) -> list[dict]:
    if rule.reference == "previous":
        return [_previous(file, rule, analyte, points)]
    points, why = _in_unit(rule, analyte, points)
    if why:
        return [_row(rule, analyte, "cannot be assessed", why)]
    if not starts:
        return [_row(rule, analyte, "cannot be assessed",
                     f"{no_start}: the rule counts from the start of a line of therapy")]
    out = []
    for k, start in enumerate(starts):  # the newest line is the latest window, values or not
        nxt = starts[k + 1] if k + 1 < len(starts) else None
        mine = [p for p in points if nxt is None or p["date"] < nxt]
        if nxt is not None and not any(p["date"] > start for p in mine):
            continue  # an earlier line with no value of its own
        out.append(_window(file, rule, analyte, mine, start, nxt is None))
    return out


def _uses_limits(rule: MarkerRule) -> bool:
    return bool(rule.reference == "upper limit" or rule.baseline_at_least_uln or rule.step_pct
                or rule.needs_above_interval
                or rule.when in ("raised, then normal", "raised, never normal",
                                 "normal before treatment"))


def _notes(file, row: dict, values: int, limits: int, undated: int) -> str:
    """What a row's reason adds: the pretreatment value's date and age, and what was left out."""
    out = []
    base, a = row["baseline"], row["analyte"]
    if base and row["start"]:
        age = _days(base["date"], row["start"])
        out.append(f"the pretreatment value is {_p(file, base)}, "
                   + (f"{count(age, 'day', 'days')} before the line's start" if age
                      else "on the line's start day"))
    if values:
        out.append(f"{count(values, 'value', 'values')} of {a} left out (not a finite number or "
                   "not an ISO date)")
    if limits and _uses_limits(row["rule"]):
        out.append(f"{count(limits, 'limit', 'limits')} of {a} left out (not a finite number), so "
                   "those values are compared without them")
    if undated:
        out.append(f"{count(undated, 'value', 'values')} with no date left out")
    return "".join(f"; {x}" for x in out)


def assess(file: PatientFile) -> list[dict]:
    """Each rule of the file's cancer on each of its analytes with a dated value, per line of
    therapy that holds values (the latest line always; a rule with no value gets one row saying
    so): ``status`` (one of ``STATUSES``) and ``reason``; ``category`` for a milestone; the
    ``reference`` point with ``why`` it is the reference; the ``values`` compared, with their
    entry ids; ``event_date``, the first value that meets the rule; ``change_pct`` against the
    reference; ``start`` of the line and whether it is the ``latest``; ``lowest_pct``, the lowest
    value in the line against the baseline; ``text``, the rule in plain words."""
    from tumorkit.workbench import labs, labs_kinetics

    rules = rules_for(file.cancer)
    if not rules:
        return []
    series = labs.series(file)
    values, limits = {}, {}
    for x in labs.left_out(file):
        tally = values if x["value_left_out"] else limits
        tally[x["analyte"]] = tally.get(x["analyte"], 0) + 1
    starts, no_start = ([], "") if all(r.reference == "previous" for r in rules) \
        else labs_kinetics.line_starts(file)
    out = []
    for rule in rules:
        present = [a for a in rule.analytes if any(p["date"] for p in series.get(a, []))]
        if not present:
            out.append(_row(rule, " or ".join(rule.analytes), "cannot be assessed",
                            f"no dated {' or '.join(rule.analytes)} value in this file",
                            text=rule.text(file.cancer)))
        for a in present:
            dated = [p for p in series[a] if p["date"]]
            out += [{**r, "text": rule.text(file.cancer),
                     "reason": r["reason"] + _notes(file, r, values.get(a, 0), limits.get(a, 0),
                                                    len(series[a]) - len(dated))}
                    for r in _assess(file, rule, a, dated, starts, no_start)]
    return out


def doubling_inputs(file: PatientFile) -> dict | None:
    """Whether the latest PSA values meet PCWG3's inputs for a doubling time (``PSADT``): the
    latest consecutive values of at least 0.2 ng/mL, first to last within 12 months, at least 3
    of them over at least 8 weeks. ``fit`` is ``labs_kinetics``' log-linear fit of those values
    (a model inference). None for a file whose cancer the rule does not cover."""
    from tumorkit.workbench import labs, labs_kinetics

    s = PSADT
    if not covers(s["cancers"], file.cancer):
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
    """The finding and alert key: the latest line's keeps the plain key; an earlier line's adds
    its start date."""
    tail = "" if row["latest"] else f":{row['start']}"
    return f"labs:{row['analyte']}:marker:{row['rule'].name}{tail}"


def read_text(rule: MarkerRule) -> str:
    """Where the rule was read, in words."""
    kind, _, where = rule.read_in.partition(": ")
    what = "the primary source" if kind == "primary" else "a secondary source"
    return f"read in {what}" + (f" ({where})" if where else "")


def _shown(row: dict) -> bool:
    """A row that becomes a finding: a rule met, or a milestone read (EGTM keeps its rise key)."""
    r = row["rule"]
    return r.reference != "previous" and (row["status"] in MET or bool(row["category"]))


def findings_and_alerts(file: PatientFile) -> tuple[list, list]:
    """The findings ``labs:<analyte>:marker:<rule name>`` (observed), for every line that holds
    values, and the alerts of the latest line: a rule met (for a milestone: a category other
    than optimal), consequence 2; trust strong when a second value confirmed it as the criteria
    ask, moderate when it is one value (not yet confirmed, or the criteria state no
    confirmation)."""
    from tumorkit.model import Alert, Finding

    findings, alerts = [], []
    for row in assess(file):
        if not _shown(row):
            continue
        r, v = row["rule"], row["values"][0]
        milestone = r.what == "milestone"
        text = (f"{row['analyte']}, {r.says} by the marker rule: {row['status']} "
                f"({row['reason']}).") if not milestone else \
            f"{row['analyte']}, by the marker rule: {row['reason']}."
        findings.append(Finding(
            key(row), text, OBSERVED, "labs", tuple(p["entry_id"] for p in row["values"]),
            {"value": v["value"] if milestone else row["change_pct"],
             "unit": v["unit"] if milestone else "percent", "status": row["status"],
             "category": row["category"], "line_start": row["start"], "rule": row["text"],
             "source": r.source.cite, "read_in": r.read_in}))
        if not row["latest"] or (milestone and row["category"] == "optimal"):
            continue
        confirmed = len(row["values"]) > 1
        if confirmed:
            why = "Two recorded values against a published marker rule, as the criteria ask."
        elif row["confirmation"] == "broken":
            why = (f"One recorded value, not confirmed: {_p(file, row['broken_by'])} did not "
                   f"confirm it ({r.asks}).")
        elif r.confirm_days is None or (milestone and row["confirmation"] == ""):
            why = f"One recorded value: {NO_CONFIRMATION}."
        else:
            why = f"One recorded value, not yet confirmed: {r.asks}."
        alerts.append(Alert(
            f"{row['analyte']} {_num(v['value'])} {v['unit']}: "
            + (f"{row['category']} by {r.says}" if milestone else f"{r.says} {row['status']}")
            + " by the marker rule, not a radiological finding",
            OBSERVED, row["text"], r.source, row["event_date"],
            "strong" if confirmed else "moderate",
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
            {"rule": "marker rules: the line of therapy they count from", "source": START_SOURCE,
             "status": IMPLEMENTED, "applies_to": "every marker rule but EGTM's"},
            {"rule": "ELN milestones: which value is the 3-, 6- or 12-month value, and the 3-month "
                     "confirmation", "source": ELN_SAMPLE, "status": IMPLEMENTED,
             "applies_to": "BCR-ABL1"}]
    return out
