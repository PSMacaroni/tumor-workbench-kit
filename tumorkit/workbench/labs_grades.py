"""Toxicity grades and kidney function for lab values, as data with their sources.

``GRADES`` holds the NCI Common Terminology Criteria for Adverse Events (CTCAE) laboratory grades
by version, so a later version can sit beside 5.0; every threshold below was read from NCI's
published CTCAE v5.0 (November 27, 2017), the page named in each row. A grade is an observed
value against a guideline threshold: it says how far a value is from its limits, not what
caused it, and it is shown for clinician review, never as dose advice.

``egfr`` is the 2021 CKD-EPI creatinine equation (no race term), a model inference with the
equation's published accuracy as its uncertainty. Adapted from MuFFLe++
``workbench/labs_reference.py`` (ctcae_grade, egfr_ckd_epi_2021); the thresholds were re-read
from NCI rather than copied.
"""

from __future__ import annotations

import math

from tumorkit.intake.labs_reference import canonical
from tumorkit.model import GUIDELINE, INFERENCE, LITERATURE, Source

CTCAE_V5 = ("CTCAE v5.0 (NCI, 2017): Common Terminology Criteria for Adverse Events version 5.0, "
            "U.S. Department of Health and Human Services, National Institutes of Health, "
            "National Cancer Institute, published November 27, 2017")
CITES = {"5.0": CTCAE_V5}

# A "below" analyte: grade 1 is below the lower limit (LLN), each later grade below a fixed
# value in the kit's canonical unit. An "above" analyte: each grade above a multiple of the upper
# limit (ULN), or of the baseline; (grade, multiple, inclusive) where inclusive means "at least"
# and otherwise "above". ``baseline`` says how a baseline counts: "if abnormal" (the baseline
# bands replace the ULN bands when the baseline was above the ULN) or "either" (the higher of
# the two grades). Grade 5 (death) and the clinical grades are not laboratory values.
_ULN_3_5_20 = ((1, 1.0, False), (2, 3.0, False), (3, 5.0, False), (4, 20.0, False))
_BASE_3_5_20 = ((1, 1.5, True), (2, 3.0, False), (3, 5.0, False), (4, 20.0, False))
GRADES: dict[str, dict[str, dict]] = {"5.0": {
    "Hemoglobin": {"term": "Anemia", "page": 3, "unit": "g/dL", "below": ((2, 10.0), (3, 8.0)),
                   "note": "grade 3 also reads transfusion indicated; grade 4 (life-threatening "
                           "consequences) has no laboratory value"},
    "Neutrophils (absolute)": {"term": "Neutrophil count decreased", "page": 82,
                               "unit": "x10^9/L", "below": ((2, 1.5), (3, 1.0), (4, 0.5))},
    "Platelets": {"term": "Platelet count decreased", "page": 82, "unit": "x10^9/L",
                  "below": ((2, 75.0), (3, 50.0), (4, 25.0))},
    "White cells": {"term": "White blood cell decreased", "page": 83, "unit": "x10^9/L",
                    "below": ((2, 3.0), (3, 2.0), (4, 1.0))},
    "ALT": {"term": "Alanine aminotransferase increased", "page": 78, "above": _ULN_3_5_20,
            "baseline": "if abnormal", "over_baseline": _BASE_3_5_20},
    "AST": {"term": "Aspartate aminotransferase increased", "page": 78, "above": _ULN_3_5_20,
            "baseline": "if abnormal", "over_baseline": _BASE_3_5_20},
    "Alkaline phosphatase": {
        "term": "Alkaline phosphatase increased", "page": 78,
        "above": ((1, 1.0, False), (2, 2.5, False), (3, 5.0, False), (4, 20.0, False)),
        "baseline": "if abnormal",
        "over_baseline": ((1, 2.0, True), (2, 2.5, False), (3, 5.0, False), (4, 20.0, False))},
    "Bilirubin (total)": {
        "term": "Blood bilirubin increased", "page": 78,
        "above": ((1, 1.0, False), (2, 1.5, False), (3, 3.0, False), (4, 10.0, False)),
        "baseline": "if abnormal",
        "over_baseline": ((1, 1.0, False), (2, 1.5, False), (3, 3.0, False), (4, 10.0, False))},
    "Creatinine": {
        "term": "Creatinine increased", "page": 80,
        "above": ((1, 1.0, False), (2, 1.5, False), (3, 3.0, False), (4, 6.0, False)),
        "baseline": "either", "over_baseline": ((2, 1.5, False), (3, 3.0, False))},
}}

CKD_EPI_2021 = Source(LITERATURE, "Inker et al., N Engl J Med 2021, doi:10.1056/NEJMoa2102953: "
                                  "the 2021 CKD-EPI creatinine equation, without a race term; "
                                  "test values from the National Kidney Foundation's "
                                  "implementation guidance (Clin Chem 2022;68:511-20)")
EGFR_UNIT = "mL/min/1.73 m2"
EGFR_ACCURACY = ("in the validation set of Inker et al. 2021, 85 percent or more of estimates were "
                 "within 30 percent of measured GFR")


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _over(v: float, cut: float, inclusive: bool) -> bool:
    """``v`` at least (inclusive) or above ``cut``; a value equal to it but for float rounding
    (1.5 x 1.2 is 1.7999999999999998) counts as equal."""
    if math.isclose(v, cut, rel_tol=1e-9, abs_tol=1e-12):
        return inclusive
    return v > cut


def _under(v: float, cut: float) -> bool:
    return v < cut and not math.isclose(v, cut, rel_tol=1e-9, abs_tol=1e-12)


def _band(bands, i: int, ref: float, name: str, unit: str) -> str:
    g, m, inclusive = bands[i]
    up = f", up to {bands[i + 1][1]:g} x {name}" if i + 1 < len(bands) else ""
    return (f"grade {g}: {'at least' if inclusive else 'above'} {m:g} x {name}{up} ({name} "
            f"{ref:g} {unit})")


def _above(bands, v: float, ref: float, name: str, unit: str) -> tuple[int, str]:
    """The highest band ``v`` reaches, as (grade, rule text); (0, "") for none."""
    hit = [i for i, (_g, m, inclusive) in enumerate(bands) if _over(v, m * ref, inclusive)]
    return (bands[hit[-1]][0], _band(bands, hit[-1], ref, name, unit)) if hit else (0, "")


def grade(analyte: str, value, unit: str, low, high, baseline=None,
          version: str = "5.0") -> dict | None:
    """The CTCAE grade of one value. ``low`` and ``high`` are its reference interval and
    ``baseline`` the patient's value before treatment, all in ``unit``. None when the version's
    table does not grade the analyte (by the kit's canonical name); otherwise a dict whose
    ``grade`` is 1 to 4, or None with ``reason`` saying why (within the limits, no limit given,
    a unit the reference table does not convert, a number that is not finite)."""
    table = GRADES.get(version) if isinstance(version, str) else None
    if table is None:
        return {"analyte": str(analyte)[:40], "grade": None, "version": str(version)[:40],
                "rule": "", "source": None,
                "reason": f"CTCAE version {str(version)[:40]} is not in this kit (it has "
                          f"{', '.join(GRADES)})"}
    spec = table.get(analyte) if isinstance(analyte, str) else None
    if spec is None:
        return None
    out = {"analyte": analyte, "grade": None, "version": version, "term": spec["term"],
           "rule": "", "reason": "", "note": spec.get("note", ""),
           "source": Source(GUIDELINE, f"{CITES[version]}; {spec['term']}, page {spec['page']}")}
    numbers = {"value": value, "reference low": low, "reference high": high,
               "baseline": baseline}
    for what, x in numbers.items():
        if (x is not None or what == "value") and not _finite(x):
            return {**out, "reason": f"the {what} {str(x)[:40]!r} is not a finite number"}
    try:  # every number into the kit's canonical unit for this analyte
        v, low, high, baseline = (None if x is None else canonical(analyte, x, str(unit))[1]
                                  for x in (value, low, high, baseline))
        canon = canonical(analyte, 1, str(unit))[2]
    except ValueError as err:
        return {**out, "reason": str(err)}
    out.update(value=v, unit=canon)
    if "below" in spec:
        g, rule = 0, ""
        cuts = spec["below"]
        if low is not None and _under(v, low):
            g, rule = 1, f"grade 1: below the lower limit ({low:g}), at or above {cuts[0][1]:g}"
        for i, (gk, cut) in enumerate(cuts):
            if _under(v, cut):
                nxt = f", at or above {cuts[i + 1][1]:g}" if i + 1 < len(cuts) else ""
                g, rule = gk, f"grade {gk}: below {cut:g}{nxt}"
        if not g:
            return {**out, "reason": "no lower reference limit: grade 1 is counted from it"
                    if low is None else "not below the lower limit: no CTCAE grade"}
        return {**out, "grade": g, "rule": f"CTCAE v{version} {spec['term']}, {rule} {canon}"}
    if high is None or high <= 0:
        return {**out, "reason": "no upper reference limit above zero: CTCAE grades this "
                                 "analyte from it"}
    if baseline is not None and baseline <= 0:
        return {**out, "reason": "the baseline is not above zero"}
    if spec["baseline"] == "if abnormal":
        if baseline is not None and _over(baseline, high, False):
            g, rule = _above(spec["over_baseline"], v, baseline, "baseline", canon)
            basis = "the baseline was abnormal (above the upper limit)"
        else:
            g, rule = _above(spec["above"], v, high, "ULN", canon)
            basis = ("no baseline given: graded as if the baseline were normal"
                     if baseline is None else "the baseline was normal")
    else:  # "either": the higher grade of the two
        g, rule = _above(spec["above"], v, high, "ULN", canon)
        basis = "against the upper limit"
        if baseline is not None:
            gb, rb = _above(spec["over_baseline"], v, baseline, "baseline", canon)
            if gb > g:
                g, rule, basis = gb, rb, "against the baseline"
    if not g:
        return {**out, "reason": f"not in a CTCAE grade band ({basis})"}
    return {**out, "grade": g, "rule": f"CTCAE v{version} {spec['term']}, {rule}; {basis}"}


def egfr(creatinine_mg_dl, age, sex) -> dict | None:
    """The 2021 CKD-EPI creatinine equation (Inker et al. 2021), mL/min/1.73 m2:
    142 x min(Scr/k, 1)^a x max(Scr/k, 1)^-1.200 x 0.9938^age x 1.012 if female, with k 0.7 or
    0.9 and a -0.241 or -0.302 (female, male). Adults only (18 and over), as the equation and
    the National Kidney Foundation's guidance say. None without a positive finite creatinine
    in mg/dL, an age of 18 or more, or a sex of female or male."""
    sex = sex.strip().lower() if isinstance(sex, str) else None
    if not (_finite(creatinine_mg_dl) and creatinine_mg_dl > 0 and _finite(age) and age >= 18
            and sex in ("female", "male")):
        return None
    female = sex == "female"
    k, alpha = (0.7, -0.241) if female else (0.9, -0.302)
    r = creatinine_mg_dl / k
    value = (142 * min(r, 1) ** alpha * max(r, 1) ** -1.2 * 0.9938 ** age
             * (1.012 if female else 1))
    return {"value": value, "unit": EGFR_UNIT, "creatinine_mg_dl": creatinine_mg_dl,
            "age": age, "sex": sex, "equation": "2021 CKD-EPI creatinine, without race",
            "uncertainty": 0.3 * value, "uncertainty_note": EGFR_ACCURACY,
            "evidence": INFERENCE, "source": CKD_EPI_2021}
