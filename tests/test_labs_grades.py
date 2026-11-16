import math

import pytest

from tumorkit.model import GUIDELINE, INFERENCE, LITERATURE
from tumorkit.workbench.labs_grades import GRADES, egfr, grade


def g(analyte, value, low=None, high=None, baseline=None, unit=None):
    units = {"Hemoglobin": "g/dL", "Creatinine": "mg/dL", "Bilirubin (total)": "mg/dL"}
    r = grade(analyte, value, unit or units.get(analyte, "x10^9/L" if high is None else "U/L"),
              low, high, baseline)
    return r["grade"]


@pytest.mark.parametrize("analyte, low, cuts", [
    # (value, grade) just below, at and just above each boundary; CTCAE v5.0 pages 82-83
    ("Neutrophils (absolute)", 1.56, [(1.56, None), (1.559, 1), (1.5, 1), (1.499, 2), (1.0, 2),
                                      (0.999, 3), (0.5, 3), (0.499, 4)]),
    ("Platelets", 150.0, [(150.0, None), (149.9, 1), (75.0, 1), (74.9, 2), (50.0, 2),
                          (49.9, 3), (25.0, 3), (24.9, 4)]),
    ("White cells", 3.4, [(3.4, None), (3.39, 1), (3.0, 1), (2.99, 2), (2.0, 2), (1.99, 3),
                          (1.0, 3), (0.99, 4)]),
    # page 3: grade 3 is the highest laboratory grade of anemia
    ("Hemoglobin", 12.0, [(12.0, None), (11.99, 1), (10.0, 1), (9.99, 2), (8.0, 2),
                          (7.99, 3), (4.0, 3)]),
])
def test_low_counts_at_each_boundary(analyte, low, cuts):
    for value, expected in cuts:
        assert g(analyte, value, low=low) == expected, (analyte, value)


@pytest.mark.parametrize("analyte", ["ALT", "AST"])
def test_aminotransferases_against_the_upper_limit_and_an_abnormal_baseline(analyte):
    for value, expected in [(40, None), (40.1, 1), (120, 1), (120.1, 2), (200, 2), (200.1, 3),
                            (800, 3), (800.1, 4)]:
        assert g(analyte, value, high=40) == expected, value
        assert g(analyte, value, high=40, baseline=30) == expected, value   # normal baseline
    for value, expected in [(89.9, None), (90, 1), (180, 1), (180.1, 2), (300, 2), (300.1, 3),
                            (1200, 3), (1200.1, 4)]:   # baseline 60, above the limit of 40
        assert g(analyte, value, high=40, baseline=60) == expected, value


def test_alkaline_phosphatase():
    for value, expected in [(100, None), (100.1, 1), (250, 1), (250.1, 2), (500, 2),
                            (500.1, 3), (2000, 3), (2000.1, 4)]:
        assert g("Alkaline phosphatase", value, high=100) == expected, value
    for value, expected in [(299.9, None), (300, 1), (375, 1), (375.1, 2)]:  # baseline 150
        assert g("Alkaline phosphatase", value, high=100, baseline=150) == expected, value


def test_bilirubin_even_where_float_rounding_would_move_a_boundary():
    for value, expected in [(1.2, None), (1.21, 1), (1.8, 1), (1.81, 2), (3.6, 2), (3.61, 3),
                            (12.0, 3), (12.01, 4)]:   # 1.5 x 1.2 is 1.7999999999999998
        assert g("Bilirubin (total)", value, high=1.2) == expected, value
    for value, expected in [(2.0, None), (2.01, 1), (3.0, 1), (3.01, 2)]:   # baseline 2.0
        assert g("Bilirubin (total)", value, high=1.2, baseline=2.0) == expected, value


def test_creatinine_takes_the_higher_of_the_limit_and_the_baseline_grade():
    for value, expected in [(1.0, None), (1.01, 1), (1.5, 1), (1.51, 2), (3.0, 2), (3.01, 3),
                            (6.0, 3), (6.01, 4)]:
        assert g("Creatinine", value, high=1.0) == expected, value
    assert g("Creatinine", 0.75, high=1.0, baseline=0.5) is None      # 1.5 x baseline
    assert g("Creatinine", 0.76, high=1.0, baseline=0.5) == 2         # above it, within ULN
    r = grade("Creatinine", 1.6, "mg/dL", None, 1.0, 0.5)
    assert r["grade"] == 3 and "baseline" in r["rule"]


def test_a_grade_names_its_version_rule_and_source():
    r = grade("Neutrophils (absolute)", 0.8, "x10^9/L", 1.56, 6.45)
    assert r["grade"] == 3 and r["version"] == "5.0" and r["term"] == "Neutrophil count decreased"
    assert r["source"].kind == GUIDELINE
    assert r["source"].cite.startswith("CTCAE v5.0 (NCI, 2017)") and "page 82" in r["source"].cite
    assert r["rule"].startswith("CTCAE v5.0 Neutrophil count decreased, grade 3")
    assert list(GRADES) == ["5.0"]
    within = grade("ALT", 30, "U/L", 7, 45)
    assert within["grade"] is None and "not in a CTCAE grade band" in within["reason"]
    assert "as if the baseline were normal" in grade("ALT", 50, "U/L", 7, 45)["rule"]


def test_other_units_are_converted_first():
    assert g("Neutrophils (absolute)", 900, low=1560, unit="cells/µL") == 3
    assert g("Platelets", 24000, low=150000, unit="/µL") == 4
    assert g("Hemoglobin", 79, low=120, unit="g/L") == 3


def test_a_missing_interval():
    r = grade("Neutrophils (absolute)", 1.52, "x10^9/L", None, None)
    assert r["grade"] is None and "no lower reference limit" in r["reason"]
    assert grade("Neutrophils (absolute)", 0.4, "x10^9/L", None, None)["grade"] == 4
    r = grade("ALT", 300, "U/L", 7, None)
    assert r["grade"] is None and "no upper reference limit" in r["reason"]


def test_a_unit_the_table_does_not_know():
    r = grade("Neutrophils (absolute)", 0.8, "furlongs", 1.56, 6.45)
    assert r["grade"] is None and "furlongs" in r["reason"]
    assert len(grade("ALT", 300, "x" * 500, 7, 45)["reason"]) < 200


@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf, True, "6,500", None])
def test_nan_inf_and_text_are_refused(bad):
    r = grade("Hemoglobin", bad, "g/dL", 12.0, 15.5)
    assert r["grade"] is None and "not a finite number" in r["reason"]
    if bad is not None:
        assert "not a finite number" in grade("ALT", 300, "U/L", 7, bad)["reason"]
        assert "not a finite number" in grade("ALT", 300, "U/L", 7, 45, bad)["reason"]


def test_analytes_and_versions_it_does_not_grade():
    assert grade("CA 15-3", 80, "U/mL", None, 30) is None
    assert grade(None, 80, "U/mL", None, 30) is None
    r = grade("ALT", 300, "U/L", 7, 45, version="6.0")
    assert r["grade"] is None and "6.0 is not in this kit" in r["reason"]


@pytest.mark.parametrize("age, sex, creatinine, expected", [
    # the National Kidney Foundation's test values for the 2021 CKD-EPI creatinine equation
    (18, "male", 0.90, 127), (18, "male", 0.91, 125), (18, "female", 0.70, 128),
    (18, "female", 0.71, 126), (90, "male", 0.50, 97), (90, "male", 1.50, 44),
    (90, "female", 0.50, 89), (90, "female", 1.50, 33)])
def test_egfr_against_the_published_test_values(age, sex, creatinine, expected):
    r = egfr(creatinine, age, sex)
    assert round(r["value"]) == expected
    assert r["evidence"] == INFERENCE and r["source"].kind == LITERATURE
    assert "Inker" in r["source"].cite and math.isclose(r["uncertainty"], 0.3 * r["value"])


@pytest.mark.parametrize("creatinine, age, sex", [
    (0.9, 17, "male"), (0.9, 40, None), (0.9, 40, "other"), (math.nan, 40, "female"),
    (0, 40, "female"), (-1, 40, "male"), (0.9, math.inf, "male"), (True, 40, "male"),
    ("0.9", 40, "male")])
def test_egfr_is_none_without_its_inputs(creatinine, age, sex):
    assert egfr(creatinine, age, sex) is None


def test_egfr_reads_sex_in_any_case():
    assert egfr(0.9, 18, " Male ")["sex"] == "male"
