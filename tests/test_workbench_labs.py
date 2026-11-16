from dataclasses import replace

import pytest

from tumorkit.model import LITERATURE, OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import labs

NOW = "2026-01-01T00:00:00+00:00"


def ca153(month, v):   # one CA 15-3 value, interval below 30
    return Entry(kind="lab", name="CA 15-3", date=f"2026-{month:02d}-05", workbench="labs",
                 result=f"{v} U/mL",
                 details={"analyte": "CA 15-3", "value": v, "unit": "U/mL", "low": None,
                          "high": 30.0, "ref_source": "the lab report", "ref_cite": "",
                          "known": True, "reported": f"{v} U/mL"})


def breast_file(values, cancer="breast"):   # values a month apart, all in version 2
    f = new_file("P-0001", "Example", cancer, now=NOW)
    return add_version(f, [ca153(m, v) for m, v in enumerate(values, start=1)], "labs", now=NOW)


def test_the_egtm_rise_needs_25_percent_and_a_value_above_the_interval():
    assert [a.what for a in labs.WORKBENCH.alerts(breast_file([20, 24]))] == []  # +20 percent
    assert [a.what for a in labs.WORKBENCH.alerts(breast_file([20, 26]))] == []  # +30, below 30
    a = labs.WORKBENCH.alerts(breast_file([28, 44]))[0]
    assert a.evidence == OBSERVED and a.threshold.kind == LITERATURE and "EGTM" in a.threshold.cite
    assert a.consequence == 2 and a.trust == "moderate" and "second specimen" in a.why_trust
    assert a.opens == ("labs", "e0002") and a.key == "labs:CA 15-3:rise:EGTM breast"


def test_the_breast_rule_is_not_applied_to_another_cancer():
    assert labs.WORKBENCH.alerts(breast_file([28, 44], cancer="colorectal")) == []
    assert [f.key for f in labs.WORKBENCH.findings(breast_file([28, 44], "colorectal"))] == [
        "labs:CA 15-3:latest"]


def test_rises_are_public_with_their_points_and_percent():
    [r] = labs.rises(breast_file([28, 44]))
    assert r["analyte"] == "CA 15-3" and r["rule"] is labs.RULES[0]
    assert (r["before"]["entry_id"], r["after"]["entry_id"]) == ("e0001", "e0002")
    assert round(r["pct"]) == 57 and labs.rises(breast_file([20, 24])) == []
    assert [x[0] for x in labs._rises(breast_file([28, 44]))] == ["CA 15-3"]


def test_rise_rules_for_a_cancer_are_those_its_source_covers():
    assert labs.rise_rules_for("breast") == labs.RULES
    assert labs.rise_rules_for("colorectal") == []


def test_series_flags_and_one_latest_finding_per_analyte():
    f = breast_file([20, 44])
    points = labs.series(f)["CA 15-3"]
    assert [p["flag"] for p in points] == ["in range", "high"]
    keys = [x.key for x in labs.WORKBENCH.findings(f)]
    assert keys == ["labs:CA 15-3:latest", "labs:CA 15-3:rise:EGTM breast"]
    latest = labs.WORKBENCH.findings(f)[0]
    assert latest.evidence == OBSERVED and latest.detail["value"] == 44
    assert latest.detail["ref_source"] == "the lab report" and latest.detail["ref_cite"] == ""
    assert "the lab report's own interval" in latest.text


def test_an_interval_from_the_reference_table_names_its_source():
    e = ca153(1, 44)
    e = replace(e, details={**e.details, "ref_source": "reference table",
                            "ref_cite": "Mayo Clinic Laboratories"})
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [e], "v", now=NOW)
    [latest] = labs.WORKBENCH.findings(f)
    assert latest.detail["ref_cite"] == "Mayo Clinic Laboratories"
    assert "from the reference table (Mayo Clinic Laboratories)" in latest.text


def test_an_undated_value_breaks_neither_the_series_nor_the_rise():
    f = add_version(breast_file([28, 44]), [replace(ca153(3, 20), date=None)], "undated",
                    now=NOW)
    assert [p["date"] for p in labs.series(f)["CA 15-3"]] == ["2026-01-05", "2026-02-05", None]
    [a] = labs.WORKBENCH.alerts(f)     # the rise still compares the two dated values
    assert a.opens == ("labs", "e0002")
    latest = labs.WORKBENCH.findings(f)[0]
    assert latest.entry_ids == ("e0002",)


def test_a_withdrawn_value_stops_counting():
    f = breast_file([28, 44])
    g = add_version(f, withdraw=["e0002"], event="wrong specimen", now=NOW)
    assert labs.WORKBENCH.alerts(g) == [] and len(labs.series(g)["CA 15-3"]) == 1


def test_two_rules_on_one_analyte_give_two_findings_and_two_alerts(monkeypatch):
    from tumorkit import timeline

    other = replace(labs.RULES[0], name="second rule", pct=50.0)
    monkeypatch.setattr(labs, "RULES", [labs.RULES[0], other])
    f = breast_file([28, 44])  # +57 percent: both rules find it
    keys = [a.key for a in labs.WORKBENCH.alerts(f)]
    assert keys == ["labs:CA 15-3:rise:EGTM breast", "labs:CA 15-3:rise:second rule"]
    rises = [x.key for x in labs.WORKBENCH.findings(f) if ":rise:" in x.key]
    assert rises == keys
    d = timeline.diff(add_version(f, withdraw=["e0002"], event="wrong specimen", now=NOW), 2, 3)
    assert [a.key for a in d["alerts_cleared"]] == keys  # neither is dropped


def test_there_is_exactly_one_rule_and_the_workbench_is_registered():
    assert len(labs.RULES) == 1 and labs.RULES[0].pct == 25.0
    assert labs.RULES[0].name == "EGTM breast"
    assert "latest two dated values" in labs.WORKBENCH.methods()[1]["rule"]
    assert labs.WORKBENCH.page == "app.views.labs:render" and labs.WORKBENCH.status == "implemented"
    cites = [m["source"].cite for m in labs.WORKBENCH.methods() if m["source"]]
    assert len(cites) == 1 and "EGTM" in cites[0]


# --- in depth: kinetics, grades, eGFR -----------------------------------------------------------

def value(analyte, d, v, unit, low=None, high=None):   # a synthetic lab entry
    return Entry(kind="lab", name=analyte, date=d, workbench="labs", result=f"{v} {unit}",
                 details={"analyte": analyte, "value": v, "unit": unit, "low": low,
                          "high": high, "ref_source": "the lab report", "ref_cite": "",
                          "known": True, "reported": f"{v} {unit}"})


def synthetic_file(entries, profile=None, cancer="breast", dates="calendar"):
    f = new_file("P-0002", "Synthetic", cancer, kind="synthetic", dates=dates, profile=profile,
                 now=NOW)
    return add_version(f, entries, "synthetic values", now=NOW)


def test_both_synthetic_patients_get_kinetics_grades_and_egfr_with_their_labels():
    from tumorkit import synthetic
    from tumorkit.model import GUIDELINE, INFERENCE

    breast, crc = synthetic.build()
    found = {x.key: x for x in labs.WORKBENCH.findings(breast)}
    kin = found["labs:CA 15-3:kinetics"]
    assert kin.evidence == INFERENCE and kin.detail["uncertainty"] > 0
    assert kin.detail["doubling_days"] > 0 and "95% interval" in kin.text
    assert len(kin.entry_ids) == 6
    [grade] = [x for x in found.values() if ":grade:" in x.key]
    assert grade.key.startswith("labs:Alkaline phosphatase:grade:") and grade.evidence == OBSERVED
    assert grade.detail["value"] == 1 and "CTCAE v5.0" in grade.text
    egfr = found["labs:Creatinine:egfr"]
    assert egfr.evidence == INFERENCE and round(egfr.detail["value"]) == 91
    assert "age 56, female" in egfr.text and egfr.detail["uncertainty"] > 0
    # the kinetics raise nothing: the only lab alert is the EGTM rise
    assert [a.key for a in labs.WORKBENCH.alerts(breast)] == ["labs:CA 15-3:rise:EGTM breast"]
    crc_found = {x.key: x for x in labs.WORKBENCH.findings(crc)}
    assert "half-life" in crc_found["labs:CEA:kinetics"].text
    assert sum(":grade:" in k for k in crc_found) == 4  # three anemias and one ALP, all grade 1
    assert labs.WORKBENCH.alerts(crc) == []              # a falling CEA raises nothing
    assert labs.kidney(crc)["reason"] == "no dated creatinine value"
    for f in (breast, crc):
        keys = [x.key for x in labs.WORKBENCH.findings(f)]
        assert len(keys) == len(set(keys)) and all(k.startswith("labs:") for k in keys)
    assert all(m["source"] for m in labs.methods_in_depth())
    assert GUIDELINE in {m["source"].kind for m in labs.methods_in_depth()}


def test_an_earlier_version_of_the_breast_file_has_what_it_had_then():
    from tumorkit import synthetic

    breast = synthetic.build()[0]
    n = next(v.n for v in breast.versions if v.event == "Baseline blood tests")
    then = {x.key for x in labs.WORKBENCH.findings(breast.at(n))}
    assert "labs:Creatinine:egfr" in then              # the profile had sex and birth year
    assert not [k for k in then if ":kinetics" in k or ":grade:" in k]   # one value each
    assert labs.WORKBENCH.alerts(breast.at(n)) == []


def test_grade_three_or_higher_is_an_alert_and_grade_two_is_not():
    from tumorkit.model import GUIDELINE

    f = synthetic_file([value("Neutrophils (absolute)", "2026-01-05", 1.2, "x10^9/L", 1.56, 6.45),
                        value("Neutrophils (absolute)", "2026-02-05", 0.8, "x10^9/L", 1.56,
                              6.45)], cancer="colorectal")
    [a] = labs.WORKBENCH.alerts(f)
    assert a.key == "labs:Neutrophils (absolute):grade:e0002" and a.opens == ("labs", "e0002")
    assert a.evidence == OBSERVED and a.consequence == 2 and a.threshold.kind == GUIDELINE
    assert "grade 3" in a.what and a.rule.startswith("CTCAE v5.0")
    grades = [x for x in labs.WORKBENCH.findings(f) if ":grade:" in x.key]
    assert [x.detail["value"] for x in grades] == [2, 3]


def test_a_value_after_a_treatment_start_is_graded_against_its_baseline():
    alt = [value("ALT", "2026-01-01", 60, "U/L", 7, 45),     # baseline, above the limit
           value("ALT", "2026-02-15", 89, "U/L", 7, 45),     # under 1.5 x baseline: no grade
           value("ALT", "2026-03-15", 95, "U/L", 7, 45),     # 1.5 x baseline or more: grade 1
           Entry(kind="treatment", name="Drug", date="2026-01-20", details={})]
    rows = {r["point"]["entry_id"]: r for r in labs.grades(synthetic_file(alt))}
    assert rows["e0001"]["baseline"] is None and rows["e0001"]["grade"]["grade"] == 1
    assert rows["e0002"]["grade"]["grade"] is None and rows["e0002"]["baseline"]["value"] == 60
    assert rows["e0003"]["grade"]["grade"] == 1 and "baseline was abnormal" in rows["e0003"][
        "grade"]["rule"]


def creatinine(v=0.9):
    return value("Creatinine", "2026-01-05", v, "mg/dL", 0.59, 1.04)


@pytest.mark.parametrize("profile, reason", [
    ({}, "no sex"), ({"sex": "female"}, "no birth year"),
    ({"sex": "other", "birth_year": 1960}, "no sex"),
    ({"sex": 5, "birth_year": 1960}, "no sex"), ({"sex": "male", "birth_year": "1960"},
                                                 "no birth year"),
    ({"sex": "male", "birth_year": True}, "no birth year"),
    ({"sex": "male", "birth_year": 2015}, "for adults")])
def test_egfr_needs_sex_and_birth_year_and_says_why_not(profile, reason):
    f = synthetic_file([creatinine()], profile=profile)
    assert reason in labs.kidney(f)["reason"]
    assert "labs:Creatinine:egfr" not in [x.key for x in labs.WORKBENCH.findings(f)]


def test_egfr_from_the_latest_creatinine_with_the_age_in_that_year():
    f = synthetic_file([creatinine(0.9), replace(creatinine(1.5), date="2026-06-05")],
                       profile={"sex": "male", "birth_year": 1936})
    k = labs.kidney(f)
    assert k["result"]["age"] == 90 and round(k["result"]["value"]) == 44  # NKF test value
    assert k["point"]["entry_id"] == "e0002"
    rel = synthetic_file([creatinine()], profile={"sex": "male", "birth_year": 1960},
                         dates="relative")
    assert "relative" in labs.kidney(rel)["reason"]


def test_hand_edited_odd_details_do_not_crash_the_workbench():
    odd = [value("ALT", "2026-01-05", 300, "U/L", None, 45),
           replace(value("ALT", "2026-02-05", 310, "", 7, None),
                   details={"analyte": "ALT", "value": 310, "unit": "", "low": 7,
                            "ref_source": ["a", "list"], "ref_cite": 5}),
           value("Platelets", "2026-01-05", 20, "furlongs", 150, None),
           value("Creatinine", "2026-01-05", 2, "umol/L", None, None),
           Entry(kind="treatment", name="Drug", date="2026-01-03", details={"intent": 5}),
           Entry(kind="treatment", name="Undated", details={"end": [1]})]
    f = synthetic_file(odd, profile={"sex": ["x"], "birth_year": {"y": 1}})
    for fn in (labs.WORKBENCH.findings, labs.WORKBENCH.alerts, labs.WORKBENCH.summary,
               labs.grades, labs.kidney, labs.kinetics):
        fn(f)
    assert "not mg/dL" in labs.kidney(f)["reason"]
    reasons = [r["grade"]["reason"] for r in labs.grades(f) if r["grade"]]
    assert any("furlongs" in x for x in reasons) and any("unit" in x for x in reasons)
