"""Lab analytes: canonical names, units, conversions and reference intervals, and the one
builder every route uses to make a lab entry, so a lab value looks the same whichever way it came
in (a CSV row, a FHIR Observation, a typed form).

Intervals are Mayo Clinic Laboratories' published adult reference values (their own methods), read
from the public test catalog on 2026-10-20 (adapted from MuFFLe++). They are a reference
laboratory's intervals, not the patient's laboratory's: an interval that comes with a result (its
own lab report) always wins, because reference intervals are method-specific. ``why`` says why an
analyte matters, keyed by cancer (``"general"`` for any), each line with its source.
"""

from __future__ import annotations

import math
import re

from tumorkit.model import Entry

MAYO = "Mayo Clinic Laboratories test catalog"
READ = "read 2026-10-20"

# citations (DOIs checked on PubMed 2026-10-20, in MuFFLe++)
ASCO_2015 = ("Van Poznak et al., J Clin Oncol 2015 (ASCO guideline), doi:10.1200/JCO.2015.61.1459: "
             "CEA, CA 15-3 and CA 27-29 may be used as adjunctive assessments, not alone, in "
             "metastatic breast cancer")
EGTM_PANEL = ("EGTM breast cancer recommendations (egtm.eu; Molina et al., Tumour Biol 2005): one "
              "MUC-1 marker (CA 15-3 or CA 27.29) with CEA")
ESMO_2011 = ("Cardoso et al., Ann Oncol 2011 (ESMO guideline for locally recurrent or metastatic "
             "breast cancer), doi:10.1093/annonc/mdr372: a complete blood count, liver and renal "
             "function tests, alkaline phosphatase and calcium among the work-up's blood tests")
STEWART_2005 = ("Stewart, N Engl J Med 2005, doi:10.1056/NEJMcp042806 (hypercalcemia associated "
                "with cancer)")
PAYNE_1973 = ("Payne et al., Br Med J 1973, doi:10.1136/bmj.4.5893.643: adjusted calcium = calcium "
              "− albumin + 4.0 (mg/100 mL, g/100 mL); after adjustment the 95% limits matched the "
              "normal range")
PETRELLI_2015 = ("Petrelli et al., Acta Oncol 2015, doi:10.3109/0284186X.2015.1043026: high serum "
                 "LDH and poorer survival in solid tumors (meta-analysis of 76 studies)")
PALOMA_2 = ("Finn et al., N Engl J Med 2016 (PALOMA-2), doi:10.1056/NEJMoa1607303: grade 3-4 "
            "neutropenia in 66.4%, leukopenia in 24.8%, anemia in 5.4% with palbociclib-letrozole")
GGT_NOTE = f"{MAYO}, test GGT (8677), interpretation"
# the markers of the labs workbench's marker rules (labs_markers); no interval is in the table for
# them, so a value is flagged against its own lab report's interval or not at all
NO_INTERVAL = "no interval in the kit's table: the lab report's own interval is used when given"
PCWG3 = "Scher et al., J Clin Oncol 2016 (PCWG3), doi:10.1200/JCO.2015.64.2702"
GCIG = "Rustin et al., Int J Gynecol Cancer 2011 (GCIG), doi:10.1097/IGC.0b013e3182070f17"
IMWG = "Durie et al., Leukemia 2006 (IMWG uniform response criteria)"
ELN_2020 = "Hochhaus et al., Leukemia 2020 (ELN), doi:10.1038/s41375-020-0776-2"

U_ML = {"U/mL": 1.0, "kU/L": 1.0}
ENZYME = {"U/L": 1.0, "IU/L": 1.0, "µkat/L": 60.0}  # 1 µkat/L = 60 U/L (1 U = 1 µmol/min)
COUNT = {"x10^9/L": 1.0, "x10^3/µL": 1.0, "K/µL": 1.0, "/µL": 0.001, "cells/µL": 0.001,
         "/mm3": 0.001, "G/L": 1.0}


def _mayo(test: str, code: int, note: str = "") -> str:
    return (f"{MAYO}, test {test} (mayocliniclabs.com/test-catalog/overview/{code}), adult "
            f"reference values, {READ}" + (f"; {note}" if note else ""))


def _row(factors: dict, aliases: tuple, interval, cite: str, why: dict) -> dict:
    """One analyte; the first unit in ``factors`` is the canonical one. ``interval`` is (low,
    high), or {"female": ..., "male": ...}: a lab value carries no sex, so the wider bounds of
    the two are kept and the cite says so (nothing flagged that either interval accepts)."""
    by_sex = {}
    if isinstance(interval, dict):
        by_sex = dict(interval)
        (flo, fhi), (mlo, mhi) = interval["female"], interval["male"]
        interval = (min(flo, mlo), max(fhi, mhi))
        cite += (f"; sex not recorded here: the wider of the female ({flo:g}-{fhi:g}) and male "
                 f"({mlo:g}-{mhi:g}) intervals")
    return {"aliases": aliases, "unit": next(iter(factors)), "factors": factors,
            "low": interval[0], "high": interval[1], "cite": cite, "why": why, "by_sex": by_sex}


# canonical name -> {"aliases", "unit", "factors" {unit: factor to the canonical unit}, "low",
# "high", "cite", "why" {cancer or "general": (text, source)}}
ANALYTES: dict[str, dict] = {
    "CA 15-3": _row(U_ML, ("ca 15-3", "ca15-3", "ca 15.3", "ca 153", "cancer antigen 15-3"),
                    (None, 30.0), _mayo("CA153", 81607, "males: use not defined"),
                    {"breast": ("a MUC-1 tumor marker; with CEA, the EGTM panel",
                                f"{ASCO_2015}; {EGTM_PANEL}")}),
    "CA 27.29": _row(U_ML, ("ca 27.29", "ca27.29", "ca 27-29", "ca27-29", "ca 2729",
                            "breast carcinoma-associated antigen"),
                     (None, 38.0), _mayo("C2729", 606583, "≤38.0 U/mL; males: use not defined; "
                                                          "values vary by method"),
                     {"breast": ("a MUC-1 tumor marker, an alternative to CA 15-3",
                                 f"{ASCO_2015}; {EGTM_PANEL}")}),
    "CEA": _row({"ng/mL": 1.0, "µg/L": 1.0}, ("cea", "carcinoembryonic antigen"), (None, 3.0),
                _mayo("CEA", 8521, "nonsmokers ≤3.0 ng/mL; some smokers have values usually "
                                   "below 5.0 ng/mL"),
                {"breast": ("with a MUC-1 marker, the EGTM panel", f"{ASCO_2015}; {EGTM_PANEL}")}),
    "Alkaline phosphatase": _row(
        ENZYME, ("alp", "alkaline phosphatase", "alk phos", "alkp"),
        {"female": (35.0, 104.0), "male": (40.0, 129.0)},
        _mayo("ALP", 8340, "females ≥17 years 35-104, males ≥19 years 40-129 U/L"),
        {"general": ("raised from bone (osteoblastic activity) or liver (biliary obstruction); "
                     "GGT tells the two apart", f"{ESMO_2011}; {MAYO}, tests ALP (8340) and GGT "
                                                "(8677), interpretation")}),
    "ALT": _row(ENZYME, ("alt", "alanine aminotransferase", "sgpt"),
                {"female": (7.0, 45.0), "male": (7.0, 55.0)}, _mayo("ALT", 8362),
                {"breast": ("hepatocellular injury: liver involvement or drug toxicity",
                            ESMO_2011)}),
    "AST": _row(ENZYME, ("ast", "aspartate aminotransferase", "sgot"),
                {"female": (8.0, 43.0), "male": (8.0, 48.0)}, _mayo("AST", 8360, "≥14 years"),
                {"breast": ("hepatocellular injury: liver involvement or drug toxicity",
                            ESMO_2011)}),
    "GGT": _row(ENZYME, ("ggt", "gamma-glutamyltransferase", "gamma gt", "gamma-gt", "ggtp"),
                {"female": (5.0, 36.0), "male": (8.0, 61.0)}, _mayo("GGT", 8677, "≥18 years"),
                {"general": ("raised with ALP points to hepatobiliary disease; normal GGT with "
                             "raised ALP to bone", GGT_NOTE)}),
    "Bilirubin (total)": _row({"mg/dL": 1.0, "µmol/L": 1 / 17.1},  # 584.7 g/mol
                              ("bilirubin", "total bilirubin", "bilirubin total", "bili",
                               "t bili", "tbil"),
                              (0.0, 1.2), _mayo("BILIT", 81785, "≥18 years"),
                              {"breast": ("liver function and biliary obstruction", ESMO_2011)}),
    "Calcium (total)": _row({"mg/dL": 1.0, "mmol/L": 4.008},  # 40.08 g/mol
                            ("calcium", "ca", "total calcium", "calcium total", "serum calcium"),
                            (8.6, 10.0), _mayo("RFAMA", 113634, "18-59 years 8.6-10.0 mg/dL; "
                                                                "60-90 years 8.8-10.2 mg/dL: the "
                                                                "18-59 band is used"),
                            {"general": ("hypercalcemia of malignancy, from bone metastases or "
                                         "tumor PTHrP; read adjusted for albumin",
                                         f"{STEWART_2005}; {ESMO_2011}")}),
    "Phosphate": _row({"mg/dL": 1.0, "mmol/L": 3.097},  # 30.97 g/mol (as phosphorus)
                      ("phosphate", "phosphorus", "inorganic phosphate", "phos", "po4"),
                      (2.5, 4.5), _mayo("RFAMA", 113634, "phosphorus ≥18 years"),
                      {"general": ("read with calcium in the bone and mineral picture",
                                   "placeholder: no citation checked for this row")}),
    "LDH": _row(ENZYME, ("ldh", "ld", "lactate dehydrogenase"), (122.0, 222.0),
                _mayo("LD", 8344, "≥18 years"),
                {"general": ("a prognostic marker of tumor burden, not specific", PETRELLI_2015)}),
    "Albumin": _row({"g/dL": 1.0, "g/L": 0.1}, ("albumin", "alb", "serum albumin"), (3.5, 5.0),
                    _mayo("RFAMA", 113634),
                    {"general": ("liver synthetic function and nutrition; needed to read calcium",
                                 PAYNE_1973)}),
    "Creatinine": _row({"mg/dL": 1.0, "µmol/L": 1 / 88.42},  # 113.1 g/mol
                       ("creatinine", "creat", "cr", "serum creatinine", "scr"),
                       {"female": (0.59, 1.04), "male": (0.74, 1.35)},
                       _mayo("CRTS1", 48216, "females ≥16, males ≥15 years"),
                       {"breast": ("kidney function, for drug dosing and bone-targeted agents",
                                   ESMO_2011)}),
    "Hemoglobin": _row({"g/dL": 1.0, "g/L": 0.1, "mmol/L": 1.611},  # monomer basis
                       ("hemoglobin", "haemoglobin", "hb", "hgb"),
                       {"female": (11.6, 15.0), "male": (13.2, 16.6)},
                       _mayo("CBC", 9109, "≥18 years"),
                       {"breast": ("anemia under chemotherapy or a CDK4/6 inhibitor, or marrow "
                                   "involvement", PALOMA_2)}),
    "White cells": _row(COUNT, ("wbc", "white cells", "white blood cells", "white cell count",
                                "leukocytes", "white blood cell count"),
                        (3.4, 9.6), _mayo("CBC", 9109, "≥18 years"),
                        {"breast": ("leukopenia under a CDK4/6 inhibitor or chemotherapy",
                                    PALOMA_2)}),
    "Neutrophils (absolute)": _row(
        COUNT, ("anc", "neutrophils", "absolute neutrophils", "neutrophil count",
                "absolute neutrophil count", "neut", "neutrophils absolute"),
        (1.56, 6.45), _mayo("CBC", 9109, "≥18 years"),
        {"breast": ("neutropenia is the most common grade 3-4 toxicity of palbociclib",
                    PALOMA_2)}),
    "Platelets": _row(COUNT, ("platelets", "platelet count", "plt", "thrombocytes"),
                      {"female": (157.0, 371.0), "male": (135.0, 317.0)},
                      _mayo("CBC", 9109, "≥18 years"),
                      {"breast": ("thrombocytopenia under chemotherapy, or marrow involvement",
                                  ESMO_2011)}),
    "PSA": _row({"ng/mL": 1.0, "µg/L": 1.0},
                ("psa", "total psa", "psa total", "prostate specific antigen",
                 "prostate-specific antigen"), (None, None), NO_INTERVAL,
                {"prostate": ("PSA progression and the PSA doubling time by PCWG3", PCWG3)}),
    "CA-125": _row(U_ML, ("ca-125", "ca 125", "cancer antigen 125"),
                   (None, None), NO_INTERVAL,
                   {"ovarian": ("CA-125 response and progression by GCIG", GCIG)}),
    "M-protein": _row({"g/dL": 1.0, "g/L": 0.1},
                      ("m-protein", "m protein", "serum m-protein", "m-spike", "m spike",
                       "m-component", "m component", "monoclonal protein", "paraprotein"),
                      (None, None), NO_INTERVAL,
                      {"myeloma": ("progressive disease by the serum M-component (IMWG)", IMWG)}),
    # only the International Scale: a BCR-ABL1 percent on another scale is not comparable
    "BCR-ABL1": _row({"% IS": 1.0}, ("bcr-abl1", "bcr-abl", "bcr::abl1", "bcr-abl1 is",
                                    "bcr-abl1/abl1", "bcr-abl1 international scale"),
                     (None, None), NO_INTERVAL,
                     {"cml": ("the ELN 2020 milestones at 3, 6 and 12 months", ELN_2020)}),
}


def _norm(s: str) -> str:
    """A name or unit in one spelling: lower case, µ/μ/u alike, no spaces, ^, *, × or brackets."""
    s = (s or "").lower().replace("μ", "u").replace("µ", "u").replace("×", "x")
    s = re.sub(r"[\s^*()]", "", s).replace("10e", "10")
    return s[1:] if s.startswith("x10") else s


ALIAS = {_norm(alias): name for name, a in ANALYTES.items() for alias in (*a["aliases"], name)}


def _convert(analyte: str, unit: str) -> tuple[str, float, str, bool]:
    """(name, factor to the canonical unit, canonical unit, known)."""
    name, unit = " ".join(str(analyte or "").split()), str(unit or "").strip()
    key = ALIAS.get(_norm(name))
    if key is None:
        return name, 1.0, unit, False
    factors = ANALYTES[key]["factors"]
    factor = {_norm(u): f for u, f in factors.items()}.get(_norm(unit))
    if factor is None:
        raise ValueError(f"unit \"{unit[:40]}\" is not one the reference table converts for "
                         f"{key} ({', '.join(factors)})")
    return key, factor, ANALYTES[key]["unit"], True


def _scaled(v: float, factor: float) -> float:
    """A converted value to 4 significant digits; an unconverted one as reported."""
    return v if factor == 1 else float(f"{v * factor:.4g}")


def canonical(analyte: str, value: float, unit: str) -> tuple[str, float, str, bool]:
    """(name, value, unit, known): a known analyte under its canonical name and unit, an unknown
    one as reported. Raises ValueError when a known analyte comes in a unit with no conversion."""
    name, factor, unit, known = _convert(analyte, unit)
    return name, _scaled(float(value), factor), unit, known


def reference(analyte: str) -> tuple[float | None, float | None, str] | None:
    """(low, high, cite) from the reference table, or None when the analyte is not in it."""
    row = ANALYTES.get(analyte)
    if not row or (row.get("low") is None and row.get("high") is None):
        return None
    return row.get("low"), row.get("high"), row.get("cite", "")


def reference_for_sex(analyte: str, sex) -> tuple[float | None, float | None] | None:
    """(low, high) of the reference table's interval for ``sex`` ("female" or "male"), in the
    canonical unit; None when the analyte has one interval for both sexes or is not in the
    table, or the sex is neither. ``reference`` keeps the wider of the two, as entries store."""
    row = ANALYTES.get(analyte) if isinstance(analyte, str) else None
    sex = sex.strip().lower() if isinstance(sex, str) else None
    if not row or sex not in row.get("by_sex", {}):
        return None
    return row["by_sex"][sex]


def _interval(low: float | None, high: float | None) -> str:
    if low is not None and high is not None:
        return f" (reference {low:g} to {high:g})"
    if high is not None:
        return f" (reference below {high:g})"
    if low is not None:
        return f" (reference above {low:g})"
    return ""


def lab_entry(analyte: str, value, unit: str, *, low=None, high=None, date: str | None = None,
              source: str = "") -> Entry:
    """One lab entry. ``low`` and ``high`` are the report's own interval in the reported unit;
    without them the reference table's interval is used. Raises ValueError with the reason."""
    def finite(raw, what):
        try:
            x = float(raw)
        except OverflowError:  # a huge integer
            raise ValueError(f"the {what} is too large to be a lab value") from None
        except (TypeError, ValueError):
            x = math.nan
        if not math.isfinite(x):
            raise ValueError(f"the {what} {str(raw)[:40]!r} is not a finite number")
        return x

    number = finite(value, "value")
    low = None if low is None else finite(low, "reference low")
    high = None if high is None else finite(high, "reference high")
    if low is not None and high is not None and low > high:
        raise ValueError(f"the reference interval {low:g} to {high:g} runs backwards")
    if not str(analyte or "").strip():
        raise ValueError("no analyte name")
    # ponytail: conversions are a single factor (no offsets), so the interval scales the same way
    name, factor, canonical_unit, known = _convert(analyte, unit)
    converted = _scaled(number, factor)
    ref_source = ref_cite = ""
    if low is not None or high is not None:
        low = None if low is None else _scaled(float(low), factor)
        high = None if high is None else _scaled(float(high), factor)
        ref_source = "the lab report"
    else:
        found = reference(name)
        if found:
            low, high, ref_cite = found
            ref_source = "reference table"
    if not all(math.isfinite(x) for x in (converted, low, high) if x is not None):
        raise ValueError(f"the value or its reference interval is too large once converted to "
                         f"{canonical_unit}")
    return Entry(
        kind="lab", name=name, date=date, workbench="labs", source=source,
        result=f"{converted:g} {canonical_unit}".strip() + _interval(low, high),
        details={"analyte": name, "value": converted, "unit": canonical_unit, "low": low,
                 "high": high, "ref_source": ref_source, "ref_cite": ref_cite, "known": known,
                 "reported": f"{number:g} {str(unit or '').strip()}".strip()})
