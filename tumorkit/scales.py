"""Published scores and indices as small pure functions.

Each function takes its inputs as arguments and returns a dict: ``score``, ``group``, ``missing``
(the names of inputs not given or refused), ``reasons`` (why each was refused), ``inputs`` (as
given, cut to 40 characters), ``source`` (a ``model.Source`` that says what was read and when),
``about`` (what the published group means, as the source's finding in its own cohort, never as
this patient's outlook), ``evidence`` and ``derived_in`` (the disease the score was derived and
validated in). With an input missing or refused the score and group are None: nothing is
guessed, and nothing raises. No function reads a patient file, and none computes a dose.

Left out (docs/scales.md says why): Child-Pugh, the Nottingham Prognostic Index, IPI, FLIPI, the
Glasgow score, the Royal Marsden score, LIPI and the Residual Cancer Burden.
"""

from __future__ import annotations

import math

from tumorkit.model import GUIDELINE, INFERENCE, LITERATURE, OBSERVED, Source, finite

ALBI_SOURCE = Source(LITERATURE, (
    "Johnson PJ et al., J Clin Oncol 2015;33(6):550-558, doi:10.1200/JCO.2014.57.9151 "
    "(PMC4322258): linear predictor = 0.66 x log10 bilirubin (umol/L) - 0.085 x albumin (g/L); "
    "grade 1 at most -2.60, grade 2 above -2.60 to -1.39, grade 3 above -1.39; read in full on "
    "PMC, 2026-11-17"))
CG_SOURCE = Source(LITERATURE, (
    "Cockcroft DW, Gault MH, Nephron 1976;16(1):31-41, doi:10.1159/000180580: creatinine "
    "clearance = (140 - age) x weight (kg) / (72 x serum creatinine, mg/100 mL), 15% less in "
    "females, derived in 249 patients aged 18 to 92; read in the publisher's abstract "
    "(karger.com), 2026-11-18"))
KDIGO_SOURCE = Source(GUIDELINE, (
    "KDIGO 2024 Clinical Practice Guideline for the Evaluation and Management of Chronic Kidney "
    "Disease, Kidney Int 2024;105(4S):S117-S314, doi:10.1016/j.kint.2023.10.018, Table 2 (GFR "
    "categories, page S137) and Table 1 (CKD criteria present for at least 3 months); read in "
    "the guideline PDF from kdigo.org, 2026-11-17"))
HYS_SOURCE = Source(GUIDELINE, (
    "FDA Guidance for Industry, Drug-Induced Liver Injury: Premarketing Clinical Evaluation, July "
    "2009: possible Hy's law cases listed as aminotransferase above 3 x ULN, ALP below 2 x ULN "
    "and total bilirubin at least 2 x ULN (section IV.D.4, page 16); the components of Hy's law, "
    "the last being that no other reason explains the combination (page 5); read in the guidance "
    "PDF from fda.gov, 2026-11-17"))
ISS_SOURCE = Source(LITERATURE, (
    "Greipp PR et al., J Clin Oncol 2005;23(15):3412-3420, doi:10.1200/JCO.2005.04.242: stage I "
    "beta2-microglobulin below 3.5 mg/L and albumin at least 3.5 g/dL, stage III "
    "beta2-microglobulin at least 5.5 mg/L, stage II neither (median survival 62, 44 and 29 "
    "months); read in the abstract (PubMed 15809451), 2026-11-18"))
R_ISS_SOURCE = Source(LITERATURE, (
    "Palumbo A et al., J Clin Oncol 2015;33(26):2863-2869, doi:10.1200/JCO.2015.61.2267: R-ISS I "
    "= ISS I, no high-risk chromosomal abnormality [del(17p), t(4;14), t(14;16)] and LDH below "
    "the ULN; R-ISS III = ISS III and a high-risk abnormality or high LDH; R-ISS II all others "
    "(5-year OS 82%, 62%, 40%); read in the abstract (PubMed 26240224), 2026-11-18"))
IMDC_SOURCE = Source(LITERATURE, (
    "Heng DYC et al., J Clin Oncol 2009;27(34):5794-5799, doi:10.1200/JCO.2008.21.4809: one point "
    "each for haemoglobin below the LLN, corrected calcium above the ULN, Karnofsky below 80%, "
    "under 1 year from diagnosis to treatment, neutrophils above the ULN and platelets above the "
    "ULN; favourable 0, intermediate 1-2, poor 3-6 (2-year OS 75%, 53%, 7%); read in the "
    "abstract (PubMed 19826129), 2026-11-18"))
IGCCCG_SOURCE = Source(LITERATURE, (
    "International Germ Cell Cancer Collaborative Group, J Clin Oncol 1997;15(2):594-603, "
    "doi:10.1200/JCO.1997.15.2.594 (abstract read, PubMed 9053482: the factors and 5-year "
    "survival 91%, 79%, 48%); the cut points read in a secondary source, the EAU Guidelines on "
    "Testicular Cancer, chapter Staging and classification systems (uroweb.org), 2026-11-18"))
GLEASON_SOURCE = Source(GUIDELINE, (
    "Epstein JI et al., Am J Surg Pathol 2016;40(2):244-252, doi:10.1097/PAS.0000000000000530 "
    "(ISUP 2014 consensus: 3+3=6 is Grade Group 1, 6 the lowest score assigned) and Epstein JI "
    "et al., Eur Urol 2016;69(3):428-435, doi:10.1016/j.eururo.2015.06.046 (five grade groups: "
    "Gleason 6, 3+4, 4+3, 8 and 9-10); both read in the abstract (PubMed), 2026-11-18"))


def _shown(x):
    """An input as the result echoes it: a number, a bool or None as given, else text cut to
    40 characters."""
    if x is None or isinstance(x, bool) or finite(x):
        return x
    return str(x)[:40]


def _result(inputs: dict, reasons: dict, source: Source, about: str, evidence: str,
            derived_in: str, score=None, group=None) -> dict:
    missing = list(reasons)
    return {"score": None if missing else score, "group": None if missing else group,
            "missing": missing, "reasons": reasons,
            "inputs": {k: _shown(v) for k, v in inputs.items()}, "source": source,
            "about": about, "evidence": evidence, "derived_in": derived_in}


def _check_numbers(inputs: dict, low: dict) -> dict:
    """Why each number input is refused: absent, not a finite number, or below its lowest
    allowed value (``low`` maps a name to (bound, inclusive))."""
    out = {}
    for name, x in inputs.items():
        if name not in low:
            continue
        bound, inclusive = low[name]
        if x is None:
            out[name] = "not given"
        elif not finite(x):
            out[name] = f"{str(x)[:40]!r} is not a finite number"
        elif x < bound or (x == bound and not inclusive):
            out[name] = f"{x:g} is {'below' if inclusive else 'not above'} {bound:g}"
    return out


def _check_flags(inputs: dict, names) -> dict:
    """Why each true-or-false input is refused: a word such as "yes" is not read as true."""
    return {n: ("not given" if inputs[n] is None else
                f"{str(inputs[n])[:40]!r} is not true or false")
            for n in names if not isinstance(inputs[n], bool)}


def _at_most(a: float, b: float) -> bool:
    """``a`` at most ``b``, a value equal to it but for float rounding counting as equal."""
    return a <= b or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)


def albi(bilirubin_umol_l, albumin_g_l) -> dict:
    """The ALBI score and grade (Johnson 2015): 0.66 x log10(bilirubin, umol/L) - 0.085 x
    albumin (g/L). A grade is a published definition applied to measured values (observed);
    derived and validated in hepatocellular carcinoma."""
    inputs = {"bilirubin_umol_l": bilirubin_umol_l, "albumin_g_l": albumin_g_l}
    reasons = _check_numbers(inputs, {"bilirubin_umol_l": (0, False),
                                      "albumin_g_l": (0, True)})
    score = group = None
    if not reasons:
        score = 0.66 * math.log10(bilirubin_umol_l) - 0.085 * albumin_g_l
        group = ("grade 1" if _at_most(score, -2.60) else
                 "grade 2" if _at_most(score, -1.39) else "grade 3")
    return _result(inputs, reasons, ALBI_SOURCE,
                   "In Johnson 2015 the three grades separated survival in hepatocellular "
                   "carcinoma, grade 1 the longest; the grade describes liver function in that "
                   "cohort.", OBSERVED, "hepatocellular carcinoma", score, group)


def cockcroft_gault(age, weight_kg, creatinine_mg_dl, sex) -> dict:
    """Creatinine clearance in mL/min by Cockcroft and Gault (1976): (140 - age) x weight /
    (72 x creatinine), x 0.85 for a female. An estimate of something not measured (model
    inference), for adults (the derivation was 18 to 92 years). Nothing is derived from it
    here."""
    inputs = {"age": age, "weight_kg": weight_kg, "creatinine_mg_dl": creatinine_mg_dl,
              "sex": sex}
    reasons = _check_numbers(inputs, {"age": (18, True), "weight_kg": (0, False),
                                      "creatinine_mg_dl": (0, False)})
    if finite(age) and age >= 140:
        reasons["age"] = f"{age:g} is not below 140"
    word = sex.strip().lower() if isinstance(sex, str) else None
    if word not in ("female", "male"):
        reasons["sex"] = "not given" if sex is None else f"{str(sex)[:40]!r} is not female or male"
    score = None
    if not reasons:
        score = (140 - age) * weight_kg / (72 * creatinine_mg_dl) * (0.85 if word == "female"
                                                                     else 1)
    return _result(inputs, reasons, CG_SOURCE,
                   "An estimate of creatinine clearance in mL/min (not adjusted to body surface "
                   "area), from an equation fitted before creatinine assays were standardised.",
                   INFERENCE, "adults in 1976 (creatinine clearance measured over 24 hours)",
                   score, None)


GFR_CATEGORIES = ((90, "G1", "normal or high"), (60, "G2", "mildly decreased"),
                  (45, "G3a", "mildly to moderately decreased"),
                  (30, "G3b", "moderately to severely decreased"),
                  (15, "G4", "severely decreased"), (0, "G5", "kidney failure"))


def ckd_stage(egfr) -> dict:
    """The KDIGO GFR category of one eGFR (mL/min/1.73 m2): G1 at least 90, G2 60 to 89, G3a 45
    to 59, G3b 30 to 44, G4 15 to 29, G5 below 15; a value between two whole numbers takes the
    category of the lower bound it reaches (59.5 is G3a). The eGFR itself stays in
    ``labs_grades.egfr``."""
    inputs = {"egfr": egfr}
    reasons = _check_numbers(inputs, {"egfr": (0, True)})
    group = about = None
    if not reasons:
        group, term = next((g, t) for bound, g, t in GFR_CATEGORIES if egfr >= bound)
        about = (f"KDIGO's term for {group} is {term}. A category of one estimate is not a "
                 "diagnosis: CKD needs the criteria present for at least 3 months, and G1 or G2 "
                 "without kidney damage is not CKD.")
    return _result(inputs, reasons, KDIGO_SOURCE, about or "KDIGO's GFR category.", OBSERVED,
                   "every adult (KDIGO)", group, group)


HYS_CONDITIONS = ("aminotransferase above 3 x ULN", "total bilirubin at least 2 x ULN",
                  "alkaline phosphatase below 2 x ULN", "no other explanation")
NOT_ASSESSED = "not assessed: a clinician's review of other causes"


def hys_law(alt_xuln, ast_xuln, bilirubin_xuln, alp_xuln) -> dict:
    """Which laboratory conditions of the FDA's screen for possible Hy's law cases are met, each
    input a multiple of its upper limit: ALT or AST above 3, total bilirubin at least 2, ALP below
    2. ``conditions`` maps each to True, False or None (no value); the fourth, no other
    explanation, is always "not assessed". ``score`` counts the laboratory conditions met; it
    is None until all three are known (ALT or AST alone is enough for the first when it is above
    3)."""
    inputs = {"alt_xuln": alt_xuln, "ast_xuln": ast_xuln, "bilirubin_xuln": bilirubin_xuln,
              "alp_xuln": alp_xuln}
    bad = _check_numbers(inputs, {k: (0, True) for k in inputs})
    given = {k: v for k, v in inputs.items() if k not in bad}
    at = [given[k] for k in ("alt_xuln", "ast_xuln") if k in given]
    first = True if any(x > 3 for x in at) else (False if len(at) == 2 else None)
    second = given["bilirubin_xuln"] >= 2 if "bilirubin_xuln" in given else None
    third = given["alp_xuln"] < 2 if "alp_xuln" in given else None
    conditions = dict(zip(HYS_CONDITIONS, (first, second, third, NOT_ASSESSED), strict=True))
    if first:  # one aminotransferase above 3 settles the first condition
        bad = {k: v for k, v in bad.items() if k not in ("alt_xuln", "ast_xuln")}
    known = [c for c in (first, second, third) if c is not None]
    score = sum(known) if len(known) == 3 else None
    group = (None if score is None else "all three laboratory conditions met" if score == 3
             else "not all laboratory conditions met")
    out = _result(inputs, bad, HYS_SOURCE,
                  "The FDA lists such a pattern as a possible Hy's law case, which asks for review "
                  "of other causes; the screen does not say what caused it.", OBSERVED,
                  "trial subjects on investigational drugs (FDA guidance)", score, group)
    return {**out, "conditions": conditions}


def iss(beta2_microglobulin_mg_l, albumin_g_dl) -> dict:
    """The International Staging System of myeloma (Greipp 2005): stage I with
    beta2-microglobulin below 3.5 mg/L and albumin at least 3.5 g/dL, stage III with
    beta2-microglobulin at least 5.5 mg/L, stage II otherwise."""
    inputs = {"beta2_microglobulin_mg_l": beta2_microglobulin_mg_l, "albumin_g_dl": albumin_g_dl}
    reasons = _check_numbers(inputs, {k: (0, True) for k in inputs})
    stage = None
    if not reasons:
        b2m, alb = beta2_microglobulin_mg_l, albumin_g_dl
        stage = 3 if b2m >= 5.5 else 1 if b2m < 3.5 and alb >= 3.5 else 2
    return _result(inputs, reasons, ISS_SOURCE,
                   "In Greipp 2005 median survival was 62, 44 and 29 months in stages I, II and "
                   "III, in that cohort.", OBSERVED, "multiple myeloma, untreated and symptomatic",
                   stage, None if stage is None else f"ISS stage {'I' * stage}")


def r_iss(iss_stage, high_risk_fish, ldh_above_uln) -> dict:
    """The Revised ISS (Palumbo 2015): ``iss_stage`` 1, 2 or 3; ``high_risk_fish`` true when
    del(17p), t(4;14) or t(14;16) was found; ``ldh_above_uln`` true when LDH is above its upper
    limit."""
    inputs = {"iss_stage": iss_stage, "high_risk_fish": high_risk_fish,
              "ldh_above_uln": ldh_above_uln}
    reasons = _check_flags(inputs, ("high_risk_fish", "ldh_above_uln"))
    if isinstance(iss_stage, bool) or iss_stage not in (1, 2, 3):
        reasons["iss_stage"] = ("not given" if iss_stage is None else
                                f"{str(iss_stage)[:40]!r} is not 1, 2 or 3")
    stage = None
    if not reasons:
        risky = high_risk_fish or ldh_above_uln
        stage = 1 if iss_stage == 1 and not risky else 3 if iss_stage == 3 and risky else 2
    return _result(inputs, reasons, R_ISS_SOURCE,
                   "In Palumbo 2015 5-year overall survival was 82%, 62% and 40% in R-ISS I, II "
                   "and III, in that cohort.", OBSERVED, "newly diagnosed multiple myeloma",
                   stage, None if stage is None else f"R-ISS {'I' * stage}")


def imdc(karnofsky, months_from_diagnosis_to_treatment, haemoglobin_below_lln, calcium_above_uln,
         neutrophils_above_uln, platelets_above_uln) -> dict:
    """The IMDC (Heng) risk group: one point each for Karnofsky below 80, under 12 months from
    diagnosis to treatment, and each of the four laboratory flags (calcium is the corrected
    calcium); favourable 0, intermediate 1-2, poor 3-6."""
    flags = ("haemoglobin_below_lln", "calcium_above_uln", "neutrophils_above_uln",
             "platelets_above_uln")
    inputs = {"karnofsky": karnofsky,
              "months_from_diagnosis_to_treatment": months_from_diagnosis_to_treatment,
              **dict(zip(flags, (haemoglobin_below_lln, calcium_above_uln, neutrophils_above_uln,
                                 platelets_above_uln), strict=True))}
    reasons = {**_check_numbers(inputs, {"karnofsky": (0, True),
                                         "months_from_diagnosis_to_treatment": (0, True)}),
               **_check_flags(inputs, flags)}
    if finite(karnofsky) and karnofsky > 100:
        reasons["karnofsky"] = f"{karnofsky:g} is above 100"
    points = group = None
    if not reasons:
        points = (karnofsky < 80) + (months_from_diagnosis_to_treatment < 12) + sum(
            inputs[f] for f in flags)
        group = "favourable" if points == 0 else "intermediate" if points <= 2 else "poor"
    return _result(inputs, reasons, IMDC_SOURCE,
                   "In Heng 2009 2-year overall survival was 75%, 53% and 7% in the favourable, "
                   "intermediate and poor groups, in that cohort.", OBSERVED,
                   "metastatic renal cell carcinoma on VEGF-targeted therapy", points, group)


HISTOLOGIES = ("nonseminoma", "seminoma")
PRIMARY_SITES = ("testis", "retroperitoneum", "mediastinum")


def igcccg(histology, primary_site, nonpulmonary_visceral_metastases, afp_ng_ml, hcg_iu_l,
           ldh_xuln, afp_normal=None) -> dict:
    """The IGCCCG prognostic group from markers before chemotherapy. Nonseminoma: poor with a
    mediastinal primary, non-pulmonary visceral metastases, AFP above 10,000 ng/mL, hCG above
    50,000 IU/L or LDH above 10 x ULN; good with a testis or retroperitoneal primary, none of
    those, AFP below 1,000, hCG below 5,000 and LDH below 1.5 x ULN; else intermediate.
    Seminoma (``afp_normal`` needed, the markers not): good without non-pulmonary visceral
    metastases, intermediate with them; there is no poor seminoma group, and a raised AFP is
    outside the seminoma groups."""
    inputs = {"histology": histology, "primary_site": primary_site,
              "nonpulmonary_visceral_metastases": nonpulmonary_visceral_metastases,
              "afp_ng_ml": afp_ng_ml, "hcg_iu_l": hcg_iu_l, "ldh_xuln": ldh_xuln,
              "afp_normal": afp_normal}
    kind = histology.strip().lower() if isinstance(histology, str) else None
    site = primary_site.strip().lower() if isinstance(primary_site, str) else None
    reasons = _check_flags(inputs, ("nonpulmonary_visceral_metastases",))
    if kind not in HISTOLOGIES:
        reasons["histology"] = ("not given" if histology is None else
                                f"{str(histology)[:40]!r} is not one of {', '.join(HISTOLOGIES)}")
    group = None
    if kind == "seminoma":
        reasons.update(_check_flags(inputs, ("afp_normal",)))
        if afp_normal is False:
            reasons["afp_normal"] = "a raised AFP is outside the seminoma groups"
        if not reasons:
            group = "intermediate" if nonpulmonary_visceral_metastases else "good"
    elif kind == "nonseminoma":
        if site not in PRIMARY_SITES:
            reasons["primary_site"] = (
                "not given" if primary_site is None else
                f"{str(primary_site)[:40]!r} is not one of {', '.join(PRIMARY_SITES)}")
        reasons.update(_check_numbers(inputs, {"afp_ng_ml": (0, True), "hcg_iu_l": (0, True),
                                               "ldh_xuln": (0, True)}))
        if not reasons:
            if (site == "mediastinum" or nonpulmonary_visceral_metastases or afp_ng_ml > 10_000
                    or hcg_iu_l > 50_000 or ldh_xuln > 10):
                group = "poor"
            elif afp_ng_ml < 1_000 and hcg_iu_l < 5_000 and ldh_xuln < 1.5:
                group = "good"
            else:
                group = "intermediate"
    return _result(inputs, reasons, IGCCCG_SOURCE,
                   "In the 1997 IGCCCG cohort 5-year survival was 91%, 79% and 48% in the good, "
                   "intermediate and poor groups (every poor case a nonseminoma).", OBSERVED,
                   "metastatic germ cell tumours before cisplatin-based chemotherapy", group,
                   group)


def gleason_grade_group(primary, secondary) -> dict:
    """The ISUP grade group of a Gleason primary and secondary pattern (each 3, 4 or 5, the
    patterns contemporary grading assigns): 3+3 is 1, 3+4 is 2, 4+3 is 3, a score of 8 is 4,
    9 or 10 is 5."""
    inputs = {"primary": primary, "secondary": secondary}
    reasons = {k: ("not given" if v is None else f"{str(v)[:40]!r} is not a pattern of 3, 4 "
                                                  "or 5")
               for k, v in inputs.items() if isinstance(v, bool) or v not in (3, 4, 5)}
    group = None
    if not reasons:
        total = primary + secondary
        group = (1 if total == 6 else (2 if primary == 3 else 3) if total == 7
                 else 4 if total == 8 else 5)
    return _result(inputs, reasons, GLEASON_SOURCE,
                   "Grade groups 1 to 5 order biochemical recurrence after treatment in Epstein "
                   "2016's cohorts, group 1 the lowest.", OBSERVED, "prostate adenocarcinoma",
                   group, None if group is None else f"grade group {group}")
