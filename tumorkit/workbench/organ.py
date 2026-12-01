"""Organ function: kidney and liver function from the file's labs, and a screen of each treatment
window for the laboratory pattern the FDA lists as a possible Hy's law case. The scores are the
published ones in ``tumorkit.scales``; this module only finds their inputs in a file.

A window opens at each treatment entry's start, drugs given alongside included
(``labs_kinetics.windows``), because any drug can injure the liver. Nothing here recommends, and
no dose is computed (no creatinine clearance either: the file holds no weight)."""

from __future__ import annotations

from datetime import date

from tumorkit import scales
from tumorkit.intake import labs_reference
from tumorkit.model import (
    IMPLEMENTED,
    INFERENCE,
    OBSERVED,
    PLACEHOLDER,
    Alert,
    Finding,
    PatientFile,
    Source,
    count,
    finite,
    show_date,
)
from tumorkit.workbench import Workbench, labs, labs_kinetics, register

KEY = "organ"
BILI, ALB, ALT, AST, ALP = ("Bilirubin (total)", "Albumin", "ALT", "AST", "Alkaline phosphatase")
UMOL_PER_MG = 17.1  # bilirubin, 584.7 g/mol, as labs_reference converts it
G_L_PER_G_DL = 10.0

ALBI_DAYS = 14
ALBI_DAYS_SOURCE = Source(PLACEHOLDER, "a bilirubin and an albumin at most 14 days apart are read "
                                       "as one ALBI: a placeholder window, not the paper's")
HYS_DAYS = 30
HYS_DAYS_SOURCE = Source(PLACEHOLDER, (
    "an aminotransferase and a bilirubin at most 30 days apart are paired: a placeholder; the FDA "
    "guidance says the two are seen concurrently and gives no number of days, and published "
    "analysis conventions differ"))
TREND_SOURCE = labs_kinetics.FIT_SOURCE
ALBI_CANCERS = ("hepatocellular carcinoma", "hepatocellular", "hcc", "liver")
ALERT_CATEGORIES = ("G4", "G5")
WEIGHT_NOTE = ("a creatinine clearance (Cockcroft-Gault) needs a body weight, which this file "
               "does not hold")
CHILD_PUGH_NOTE = ("Child-Pugh is not computed: its INR cut points vary between secondary sources "
                   "and the original (Pugh 1973) graded prothrombin time; a class would also need "
                   "a clinician's grading of ascites and encephalopathy, which this file does not "
                   "hold")


def _days(a: str, b: str) -> int:
    return abs((date.fromisoformat(b) - date.fromisoformat(a)).days)


def _dated(file: PatientFile, analyte: str) -> list[dict]:
    return [p for p in labs.series(file).get(analyte, []) if p["date"]]


def kidney(file: PatientFile) -> dict:
    """The latest eGFR (``labs.kidney``) and its KDIGO category; the log-linear trend of the
    dated creatinine values when there are three or more in one unit (model inference, with the
    fit's interval); and that a creatinine clearance needs a weight."""
    k = labs.kidney(file)
    points = labs_kinetics.series(file, "Creatinine")
    category = scales.ckd_stage(k["result"]["value"]) if k["result"] else None
    trend, why = None, ""
    if len(points) >= 3:
        s = labs_kinetics.summary(points)
        trend, why = s["fit"], s["why_no_fit"]
    else:
        n = count(len(points), "dated creatinine value", "dated creatinine values")
        why = f"no trend: {n}, at least 3 are needed (placeholder minimum)"
    return {"egfr": k["result"], "reason": k["reason"], "point": k["point"],
            "category": category, "trend": trend, "trend_why": why, "points": points,
            "clearance_missing": ["weight"], "clearance_note": WEIGHT_NOTE}


def _in(analyte: str, p: dict, unit_to: float):
    """The value of ``p`` in the ALBI unit (bilirubin umol/L, albumin g/L), or None when its unit
    does not convert."""
    try:
        _name, value, _unit, _known = labs_reference.canonical(analyte, p["value"], str(p["unit"]))
    except ValueError:
        return None
    return value * unit_to


def liver(file: PatientFile) -> dict:
    """The ALBI grade from the latest bilirubin and albumin taken within ``ALBI_DAYS`` of each
    other, converted through ``labs_reference``; values whose unit does not convert are counted
    in ``unconverted``. And what a Child-Pugh class would still need."""
    bili = [(p, _in(BILI, p, UMOL_PER_MG)) for p in _dated(file, BILI)]
    alb = [(p, _in(ALB, p, G_L_PER_G_DL)) for p in _dated(file, ALB)]
    unconverted = sum(v is None for _p, v in bili + alb)
    pairs = [(b, a) for b in bili for a in alb if b[1] is not None and a[1] is not None
             and _days(b[0]["date"], a[0]["date"]) <= ALBI_DAYS]
    out = {"albi": None, "bilirubin": None, "albumin": None, "unconverted": unconverted,
           "why": "", "in_scope": file.cancer in ALBI_CANCERS, "child_pugh": CHILD_PUGH_NOTE,
           "child_pugh_missing": ["INR or prothrombin time", "ascites (clinician-graded)",
                                  "encephalopathy (clinician-graded)"]}
    if not pairs:
        usable = all(any(v is not None for _p, v in s) for s in (bili, alb))
        out["why"] = ("the file holds no dated bilirubin and albumin" if not (bili and alb) else
                      f"no bilirubin and albumin within {ALBI_DAYS} days of each other" if usable
                      else "no bilirubin or no albumin in a unit the reference table converts")
        return out
    (bp, bv), (ap, av) = max(pairs, key=lambda x: (max(x[0][0]["date"], x[1][0]["date"]),
                                                    min(x[0][0]["date"], x[1][0]["date"])))
    out.update(albi=scales.albi(bv, av), bilirubin={**bp, "umol_l": bv},
               albumin={**ap, "g_l": av})
    return out


def _multiples(file: PatientFile, analyte: str, start: str, end: str) -> tuple[list, int]:
    """The values of ``analyte`` on treatment (after ``start``, up to ``end``) as multiples of
    their own upper limit, and how many were left out for want of an upper limit above zero."""
    out, gone = [], 0
    for p in _dated(file, analyte):
        if not (p["date"] > start and (end == "ongoing" or p["date"] <= end)):
            continue
        if not (finite(p["high"]) and p["high"] > 0):
            gone += 1
            continue
        out.append({**p, "x": p["value"] / p["high"]})
    return out, gone


def _peak(points: list) -> dict | None:
    return max(points, key=lambda p: p["x"]) if points else None


def _alp_ok(alp: list, around: str, days: int):
    """True when every ALP within ``days`` of ``around`` is below 2 x ULN, False when one is not,
    None when there is none."""
    near = [p for p in alp if _days(p["date"], around) <= days]
    return None if not near else all(p["x"] < 2 for p in near)


def _met(at: list, bili: list, alp: list, days: int) -> dict | None:
    """The first (aminotransferase, bilirubin) pair at most ``days`` apart that meets all three
    laboratory conditions, the ALP read within ``days`` of the bilirubin."""
    for b in sorted(bili, key=lambda p: p["date"]):
        if b["x"] < 2:
            continue
        for a in sorted(at, key=lambda p: p["date"]):
            if a["x"] > 3 and _days(a["date"], b["date"]) <= days and _alp_ok(alp, b["date"], days):
                return {"at": a, "bilirubin": b}
    return None


def liver_injury(file: PatientFile) -> list[dict]:
    """Per treatment window: the peak ALT, AST, bilirubin and ALP as multiples of their own upper
    limits, the screen's result on those peaks (``scales.hys_law``), the pair that meets all
    three laboratory conditions on one date (``same_day``) or within ``HYS_DAYS`` (``paired``,
    a placeholder window), the eDISH point (peak aminotransferase, peak bilirubin) and the values
    left out for want of an upper limit."""
    out = []
    for w in labs_kinetics.windows(file):
        start, end = w["start"], w["end"]
        got = {a: _multiples(file, a, start, end) for a in (ALT, AST, BILI, ALP)}
        alt, ast, bili, alp = (got[a][0] for a in (ALT, AST, BILI, ALP))
        peaks = {a: _peak(got[a][0]) for a in got}
        screen = scales.hys_law(*(peaks[a]["x"] if peaks[a] else None
                                  for a in (ALT, AST, BILI, ALP)))
        at_peak = _peak(alt + ast)
        out.append({
            "name": w["name"], "entry_id": w["entry_id"], "start": start, "end": end,
            "peaks": peaks, "screen": screen, "same_day": _met(alt + ast, bili, alp, 0),
            "paired": _met(alt + ast, bili, alp, HYS_DAYS),
            "edish": ({"at": at_peak["x"], "bilirubin": peaks[BILI]["x"],
                       "days_apart": _days(at_peak["date"], peaks[BILI]["date"])}
                      if at_peak and peaks[BILI] else None),
            "no_limit": sum(got[a][1] for a in got)})
    return out


def status(w: dict) -> str:
    """A ``liver_injury`` window's screen in words."""
    if w["same_day"]:
        return "met on one date"
    if w["paired"]:
        return f"met within {HYS_DAYS} days"
    known = [c for k, c in w["screen"]["conditions"].items() if k != "no other explanation"]
    return "not met" if False in known else "cannot be assessed"


def _hys_text(file: PatientFile, w: dict) -> str:
    def at(p):
        return "no value with an upper limit" if p is None else \
            f"{p['x']:.1f} x ULN on {show_date(file, p['date'])}"

    p = w["peaks"]
    head = (f"Hy's law laboratory screen, window of {w['name'][:40]} from "
            f"{show_date(file, w['start'])}: peak ALT {at(p[ALT])}, AST {at(p[AST])}, bilirubin "
            f"{at(p[BILI])}, ALP {at(p[ALP])}; {status(w)}")
    pair = w["same_day"] or w["paired"]
    if pair:
        head += (f" (aminotransferase {pair['at']['x']:.1f} x ULN on "
                 f"{show_date(file, pair['at']['date'])}, bilirubin {pair['bilirubin']['x']:.1f} "
                 f"x ULN on {show_date(file, pair['bilirubin']['date'])})")
    gone = (f"; {count(w['no_limit'], 'value', 'values')} without an upper limit left out"
            if w["no_limit"] else "")
    return f"{head}{gone}; no other explanation: {scales.NOT_ASSESSED}."


def review(file: PatientFile) -> list[dict]:
    """Lines for clinician review at the top of the page that are not alerts: a window whose
    three laboratory conditions are met only within ``HYS_DAYS`` (a placeholder pairing)."""
    return [{"key": f"organ:liver:hys:{w['entry_id']}", "text": _hys_text(file, w),
             "evidence": OBSERVED, "entry_id": w["entry_id"]}
            for w in liver_injury(file) if w["paired"] and not w["same_day"]]


def _egfr_text(file: PatientFile, k: dict) -> str:
    e, c = k["egfr"], k["category"]
    return (f"eGFR {e['value']:.0f} {e['unit']} from creatinine {e['creatinine_mg_dl']:g} mg/dL on "
            f"{show_date(file, k['point']['date'])} (2021 CKD-EPI; {e['uncertainty_note']}): "
            f"KDIGO category {c['group']}. {c['about']}")


def _trend_text(file: PatientFile, fit: dict) -> str:
    return labs.kinetics_text(file, "Creatinine", fit)


def _albi_text(file: PatientFile, li: dict) -> str:
    r, b, a = li["albi"], li["bilirubin"], li["albumin"]
    scope = ("" if li["in_scope"] else
             f"; this file is {file.cancer[:40]} cancer, outside the score's derivation")
    return (f"ALBI {r['score']:.2f}, {r['group']} (derived in hepatocellular carcinoma{scope}): "
            f"bilirubin {b['umol_l']:.3g} umol/L on {show_date(file, b['date'])}, albumin "
            f"{a['g_l']:.3g} g/L on {show_date(file, a['date'])}.")


def findings(file: PatientFile) -> list[Finding]:
    out = []
    k = kidney(file)
    if k["egfr"]:
        e = k["egfr"]
        out.append(Finding("organ:kidney:egfr", _egfr_text(file, k), INFERENCE, KEY,
                           (k["point"]["entry_id"],),
                           {"value": e["value"], "unit": e["unit"],
                            "uncertainty": e["uncertainty"], "category": k["category"]["group"],
                            "source": scales.KDIGO_SOURCE.cite}))
    if k["trend"]:
        fit = k["trend"]
        lo, hi = fit["slope_ci"]
        out.append(Finding("organ:kidney:trend", _trend_text(file, fit), INFERENCE, KEY,
                           tuple(p["entry_id"] for p in k["points"]),
                           {"value": fit["slope_per_day"], "unit": "natural log per day",
                            "uncertainty": (hi - lo) / 2, "slope_ci": fit["slope_ci"],
                            "source": TREND_SOURCE.cite}))
    li = liver(file)
    if li["albi"]:
        out.append(Finding("organ:liver:albi", _albi_text(file, li), OBSERVED, KEY,
                           (li["bilirubin"]["entry_id"], li["albumin"]["entry_id"]),
                           {"value": li["albi"]["score"], "unit": "ALBI score",
                            "grade": li["albi"]["group"], "source": scales.ALBI_SOURCE.cite}))
    for w in liver_injury(file):
        ids = tuple(p["entry_id"] for p in w["peaks"].values() if p)
        out.append(Finding(f"organ:liver:hys:{w['entry_id']}", _hys_text(file, w), OBSERVED, KEY,
                           (w["entry_id"], *ids),
                           {"value": w["screen"]["score"], "unit": "laboratory conditions met",
                            "status": status(w), "source": scales.HYS_SOURCE.cite}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    out = []
    k = kidney(file)
    if k["category"] and k["category"]["group"] in ALERT_CATEGORIES:
        e = k["egfr"]
        out.append(Alert(
            f"eGFR {e['value']:.0f} {e['unit']}: KDIGO category {k['category']['group']}",
            INFERENCE, "the KDIGO GFR category of the latest eGFR, G4 or G5",
            scales.KDIGO_SOURCE, k["point"]["date"], "moderate",
            f"One estimate from one creatinine; {e['uncertainty_note']}.", 2,
            (KEY, k["point"]["entry_id"]), "organ:kidney:egfr:category"))
    for w in liver_injury(file):
        pair = w["same_day"]
        if pair:
            out.append(Alert(
                f"Aminotransferase {pair['at']['x']:.1f} x ULN and bilirubin "
                f"{pair['bilirubin']['x']:.1f} x ULN on "
                f"{show_date(file, pair['bilirubin']['date'])}, alkaline phosphatase below 2 x "
                f"ULN, in the window of {w['name'][:40]}: the "
                "pattern of a possible Hy's law case, which asks for review of other causes",
                OBSERVED, "aminotransferase above 3 x ULN, total bilirubin at least 2 x ULN and "
                "alkaline phosphatase below 2 x ULN on one date", scales.HYS_SOURCE,
                pair["bilirubin"]["date"], "moderate",
                "Values of one date; the guidance treats confirmation as a separate step, and "
                "other causes are a clinician's review.", 3, (KEY, w["entry_id"]),
                f"organ:liver:hys:{w['entry_id']}"))
    return out


def summary(file: PatientFile) -> dict:
    found = findings(file)
    k, li, inj = kidney(file), liver(file), liver_injury(file)
    parts = [f"eGFR {k['egfr']['value']:.0f}, {k['category']['group']}" if k["egfr"] else "no eGFR",
             f"ALBI {li['albi']['group']}" if li["albi"] else "no ALBI",
             f"{count(len(inj), 'treatment window', 'treatment windows')} screened"]
    return {"headline": "; ".join(parts), "lines": [f.text for f in found], "count": len(found)}


def methods() -> list[dict]:
    return [
        {"rule": "eGFR from the latest creatinine (2021 CKD-EPI, through the labs workbench) and "
                 "its KDIGO GFR category; an alert at G4 or G5", "source": scales.KDIGO_SOURCE,
         "status": IMPLEMENTED, "applies_to": "adults with sex and birth year, every cancer"},
        {"rule": "creatinine trend: a log-linear fit of at least 3 dated values, with its 95% "
                 "interval (model inference; no alert)", "source": TREND_SOURCE,
         "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "ALBI score and grade from the latest bilirubin and albumin (no alert)",
         "source": scales.ALBI_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer, labelled derived in hepatocellular carcinoma"},
        {"rule": f"bilirubin and albumin at most {ALBI_DAYS} days apart",
         "source": ALBI_DAYS_SOURCE, "status": IMPLEMENTED, "applies_to": "the ALBI pairing"},
        {"rule": "Hy's law laboratory screen per treatment window (a window opens at each "
                 "treatment entry's start, drugs given alongside included): aminotransferase "
                 "above 3 x ULN, total bilirubin at least 2 x ULN, ALP below 2 x ULN, each against "
                 "the value's own upper limit; an alert when all three are met on one date",
         "source": scales.HYS_SOURCE, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": f"the three met within {HYS_DAYS} days: listed for clinician review, no alert",
         "source": HYS_DAYS_SOURCE, "status": IMPLEMENTED, "applies_to": "every cancer"}]


WORKBENCH = register(Workbench(
    key=KEY, title="Organ function", kinds=("lab",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.organ:render"))
