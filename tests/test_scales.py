"""The published scales: each source's worked examples, the boundaries, and bad input."""

import math

import pytest

from tumorkit import scales
from tumorkit.model import GUIDELINE, INFERENCE, LITERATURE, OBSERVED
from tumorkit.workbench import labs_grades

BAD = (None, math.nan, math.inf, "6,500", True, [1])


def test_albi_examples_of_the_research_note_checked_by_hand():
    """Johnson 2015: 0.66 x log10(bilirubin umol/L) - 0.085 x albumin g/L. 10 and 45: -3.165,
    grade 1; 17 and 35: -2.163, grade 2; 34 and 28: -1.369, grade 3."""
    for bili, alb, score, grade in ((10, 45, -3.165, "grade 1"), (17, 35, -2.163, "grade 2"),
                                    (34, 28, -1.369, "grade 3")):
        r = scales.albi(bili, alb)
        assert round(r["score"], 3) == score and r["group"] == grade and r["missing"] == []
        assert r["evidence"] == OBSERVED and r["derived_in"] == "hepatocellular carcinoma"
    assert scales.albi(10, 45)["source"].kind == LITERATURE
    assert "JCO.2014.57.9151" in scales.albi(10, 45)["source"].cite


def test_albi_cut_points_are_inclusive_as_published():
    alb = (0.66 * math.log10(20) + 2.60) / 0.085  # gives exactly -2.60 but for rounding
    assert scales.albi(20, alb)["group"] == "grade 1"
    assert scales.albi(20, alb - 1e-6)["group"] == "grade 2"
    alb = (0.66 * math.log10(20) + 1.39) / 0.085
    assert scales.albi(20, alb)["group"] == "grade 2"
    assert scales.albi(20, alb - 1e-6)["group"] == "grade 3"


@pytest.mark.parametrize("bad", BAD + (0, -1))
def test_albi_refuses_a_bilirubin_it_cannot_take_the_log_of(bad):
    r = scales.albi(bad, 40)
    assert r["score"] is None and r["group"] is None and r["missing"] == ["bilirubin_umol_l"]
    assert r["reasons"]["bilirubin_umol_l"]


def test_cockcroft_gault_example_and_female_factor():
    """Cockcroft and Gault 1976: (140 - age) x weight / (72 x creatinine), 15% less in females.
    Male, 60 years, 70 kg, 1.0 mg/dL: 77.8 mL/min; female: 66.1."""
    m = scales.cockcroft_gault(60, 70, 1.0, "male")
    assert round(m["score"], 1) == 77.8 and m["evidence"] == INFERENCE and m["group"] is None
    assert round(scales.cockcroft_gault(60, 70, 1.0, " Female ")["score"], 1) == 66.1


def test_cockcroft_gault_says_what_is_missing_and_never_guesses():
    r = scales.cockcroft_gault(60, None, 1.0, "male")
    assert r["score"] is None and r["missing"] == ["weight_kg"]
    r = scales.cockcroft_gault(17, 70, 0, "woman")
    assert set(r["missing"]) == {"age", "creatinine_mg_dl", "sex"} and r["score"] is None
    assert scales.cockcroft_gault(140, 70, 1.0, "male")["missing"] == ["age"]


def test_ckd_epi_through_labs_grades_is_unchanged():
    """NKF test values: female 60, 1.0 mg/dL: 64.5; male 60, 1.0: 86.2; male 50, 0.8: 107.8."""
    for scr, age, sex, want in ((1.0, 60, "female", 64.5), (1.0, 60, "male", 86.2),
                                (0.8, 50, "male", 107.8)):
        assert round(labs_grades.egfr(scr, age, sex)["value"], 1) == want


@pytest.mark.parametrize("egfr,group", [(120, "G1"), (90, "G1"), (89.9, "G2"), (60, "G2"),
                                        (59.5, "G3a"), (45, "G3a"), (44, "G3b"), (30, "G3b"),
                                        (29, "G4"), (15, "G4"), (14.9, "G5"), (0, "G5")])
def test_kdigo_categories_at_their_boundaries(egfr, group):
    r = scales.ckd_stage(egfr)
    assert r["group"] == r["score"] == group and r["source"].kind == GUIDELINE
    assert "3 months" in r["about"] and "S137" in r["source"].cite


@pytest.mark.parametrize("bad", BAD + (-1,))
def test_kdigo_refuses_what_is_not_an_egfr(bad):
    assert scales.ckd_stage(bad)["group"] is None


def test_hys_law_the_note_examples():
    """FDA 2009: aminotransferase above 3 x ULN, bilirubin at least 2 x ULN, ALP below 2 x ULN.
    ALT 4 x, bilirubin 2.5 x, ALP 1 x: all three; ALP 3 x: not."""
    r = scales.hys_law(4, None, 2.5, 1)
    assert r["score"] == 3 and r["group"] == "all three laboratory conditions met"
    assert r["conditions"]["no other explanation"] == scales.NOT_ASSESSED
    r = scales.hys_law(4, 1, 2.5, 3)
    assert r["score"] == 2 and r["conditions"]["alkaline phosphatase below 2 x ULN"] is False


def test_hys_law_boundaries():
    c = scales.hys_law(3, 3, 2, 2)["conditions"]
    assert c["aminotransferase above 3 x ULN"] is False  # above 3, not at 3
    assert c["total bilirubin at least 2 x ULN"] is True
    assert c["alkaline phosphatase below 2 x ULN"] is False


def test_hys_law_with_one_aminotransferase_missing():
    r = scales.hys_law(2.0, None, 2.5, 1)  # AST might be above 3: not known
    assert r["score"] is None and r["missing"] == ["ast_xuln"]
    assert r["conditions"]["aminotransferase above 3 x ULN"] is None
    assert scales.hys_law(None, math.nan, 1, 1)["conditions"]["total bilirubin at least 2 x ULN"] \
        is False


def test_iss_and_r_iss():
    """Greipp 2005 and Palumbo 2015 as their abstracts state them."""
    assert scales.iss(3.4, 3.5)["group"] == "ISS stage I"
    assert scales.iss(3.5, 4.0)["group"] == "ISS stage II"
    assert scales.iss(3.4, 3.4)["group"] == "ISS stage II"
    assert scales.iss(5.5, 4.0)["group"] == "ISS stage III"
    assert scales.iss(5.4, None)["missing"] == ["albumin_g_dl"]
    assert scales.r_iss(1, False, False)["group"] == "R-ISS I"
    assert scales.r_iss(1, True, False)["group"] == "R-ISS II"
    assert scales.r_iss(3, False, True)["group"] == "R-ISS III"
    assert scales.r_iss(3, False, False)["group"] == "R-ISS II"
    assert scales.r_iss(2, True, True)["group"] == "R-ISS II"


@pytest.mark.parametrize("word", ["yes", "positive", 1, None])
def test_r_iss_takes_no_word_for_true(word):
    r = scales.r_iss(1, word, False)
    assert r["group"] is None and r["missing"] == ["high_risk_fish"]
    assert scales.r_iss(4, False, False)["missing"] == ["iss_stage"]
    assert scales.r_iss(True, False, False)["missing"] == ["iss_stage"]


def test_imdc_groups_and_boundaries():
    """Heng 2009: favourable 0, intermediate 1-2, poor 3-6."""
    f = (False, False, False, False)
    assert scales.imdc(80, 12, *f)["group"] == "favourable"
    assert scales.imdc(70, 12, *f)["score"] == 1
    assert scales.imdc(70, 11.9, *f)["group"] == "intermediate"
    assert scales.imdc(70, 11, True, False, False, False)["group"] == "poor"
    assert scales.imdc(10, 1, True, True, True, True)["score"] == 6
    assert scales.imdc(101, 12, *f)["missing"] == ["karnofsky"]
    assert scales.imdc(80, None, "no", *f[1:])["missing"] == [
        "months_from_diagnosis_to_treatment", "haemoglobin_below_lln"]


def test_igcccg_boundaries():
    def ns(afp=10, hcg=10, ldh=1.0, site="testis", npvm=False):
        return scales.igcccg("nonseminoma", site, npvm, afp, hcg, ldh)["group"]

    assert ns() == "good"
    assert [ns(afp=a) for a in (999, 1000, 10000, 10001)] == ["good", "intermediate",
                                                              "intermediate", "poor"]
    assert [ns(hcg=h) for h in (4999, 5000, 50000, 50001)] == ["good", "intermediate",
                                                               "intermediate", "poor"]
    assert [ns(ldh=x) for x in (1.49, 1.5, 10, 10.1)] == ["good", "intermediate",
                                                          "intermediate", "poor"]
    assert ns(site="mediastinum") == ns(npvm=True) == "poor"
    assert ns(site="Retroperitoneum") == "good"
    sem = scales.igcccg("seminoma", "mediastinum", False, None, None, None, afp_normal=True)
    assert sem["group"] == "good"
    assert scales.igcccg("seminoma", None, True, None, None, None, True)["group"] == "intermediate"
    raised = scales.igcccg("seminoma", None, False, None, None, None, afp_normal=False)
    assert raised["group"] is None and "outside" in raised["reasons"]["afp_normal"]


def test_igcccg_wrong_words():
    r = scales.igcccg("teratoma", "testis", False, 1, 1, 1)
    assert r["missing"] == ["histology"] and r["group"] is None
    r = scales.igcccg("nonseminoma", "lung", "no", 1, 1, 1)
    assert set(r["missing"]) == {"primary_site", "nonpulmonary_visceral_metastases"}
    assert len(scales.igcccg("x" * 500, None, None, None, None, None)["inputs"]["histology"]) == 40


def test_gleason_grade_groups():
    assert [scales.gleason_grade_group(p, s)["score"] for p, s in
            ((3, 3), (3, 4), (4, 3), (4, 4), (3, 5), (5, 3), (4, 5), (5, 4), (5, 5))] == [
        1, 2, 3, 4, 4, 4, 5, 5, 5]
    for bad in (2, 6, None, "4", True, math.nan):
        r = scales.gleason_grade_group(bad, 3)
        assert r["score"] is None and r["missing"] == ["primary"]


def test_every_result_has_the_same_keys_and_a_cited_source():
    results = [scales.albi(10, 45), scales.cockcroft_gault(60, 70, 1, "male"),
               scales.ckd_stage(50), scales.hys_law(1, 1, 1, 1), scales.iss(3, 4),
               scales.r_iss(1, False, False), scales.imdc(90, 24, False, False, False, False),
               scales.igcccg("seminoma", None, False, None, None, None, True),
               scales.gleason_grade_group(3, 4)]
    for r in results:
        assert {"score", "group", "missing", "reasons", "inputs", "source", "about", "evidence",
                "derived_in"} <= set(r)
        assert r["source"].cite and "read" in r["source"].cite and r["about"]
        assert "recommend" not in r["about"].lower() and "dose" not in r["about"].lower()
