"""The organ function workbench on hand-written synthetic files."""

import re
from dataclasses import replace

from tumorkit import scales, workbench
from tumorkit.intake.labs_reference import lab_entry
from tumorkit.model import (
    GUIDELINE,
    INFERENCE,
    OBSERVED,
    PLACEHOLDER,
    Entry,
    PatientFile,
    add_version,
    new_file,
)
from tumorkit.workbench import organ

NOW = "2026-11-18T00:00:00+00:00"
ADVICE = re.compile(r"recommend|should|consider|advis|\bdose|dosing|mg/m2|\bAUC\b|reduce|"
                    r"\b(?:start|stop|switch|hold)(?:ing)? (?:the |a )?(?:treatment|therapy|drug)|"
                    r"drug-induced liver injury", re.I)


def make(*entries, cancer="breast", profile=None) -> PatientFile:
    f = new_file("SYN-ORG-1", "Synthetic organ test", cancer, kind="synthetic",
                 profile=profile if profile is not None else {"sex": "female",
                                                              "birth_year": 1966}, now=NOW)
    return add_version(f, list(entries), "synthetic", now=NOW) if entries else f


def lab(name, value, unit, day, high=None, low=None):
    return lab_entry(name, value, unit, date=day, low=low, high=high)


def tx(day="2026-01-01", end=None, name="Synthetic drug A"):
    return Entry(kind="treatment", name=name, date=day, end_date=end, details={"drugs": [name]})


def liver_labs(day, alt=160, bili=3.0, alp=100, bili_day=None, alp_day=None):
    """ALT 4 x ULN (40), bilirubin 2.5 x ULN (1.2 mg/dL), ALP 1 x ULN (100) by default."""
    return [lab("ALT", alt, "U/L", day, high=40, low=0),
            lab("Bilirubin (total)", bili, "mg/dL", bili_day or day, high=1.2, low=0),
            lab("Alkaline phosphatase", alp, "U/L", alp_day or bili_day or day, high=100, low=0)]


def texts(file):
    return [f.text for f in organ.findings(file)] + [a.what + " " + a.rule + " " + a.why_trust
                                                    for a in organ.alerts(file)]


def test_the_workbench_registers_beside_labs():
    wb = workbench.register(organ.WORKBENCH)
    assert (wb.key, wb.title, wb.kinds, wb.page) == ("organ", "Organ function", ("lab",),
                                                    "app.views.organ:render")
    assert workbench.for_kind("lab").key == "labs"  # labs keeps opening lab entries
    assert all(m["source"] is not None for m in wb.methods())


def test_kidney_egfr_category_and_trend():
    f = make(lab("Creatinine", 0.9, "mg/dL", "2026-01-10"), lab("Creatinine", 1.0, "mg/dL",
                                                                 "2026-02-10"),
             lab("Creatinine", 1.0, "mg/dL", "2026-03-10"))
    k = organ.kidney(f)
    assert round(k["egfr"]["value"], 1) == 64.5 and k["category"]["group"] == "G2"
    assert k["trend"] is not None and k["clearance_missing"] == ["weight"]
    found = {x.key: x for x in organ.findings(f)}
    assert found["organ:kidney:egfr"].evidence == INFERENCE
    assert "KDIGO category G2" in found["organ:kidney:egfr"].text
    assert found["organ:kidney:trend"].evidence == INFERENCE
    assert found["organ:kidney:trend"].detail["uncertainty"] > 0
    assert organ.alerts(f) == []


def test_two_creatinine_values_give_no_trend():
    k = organ.kidney(make(lab("Creatinine", 1.0, "mg/dL", "2026-01-10"),
                          lab("Creatinine", 1.0, "mg/dL", "2026-02-10")))
    assert k["trend"] is None and "at least 3" in k["trend_why"]


def test_egfr_g4_raises_an_alert_and_creatinine_in_umol_converts():
    f = make(lab("Creatinine", 265.3, "µmol/L", "2026-03-10"))  # 3.0 mg/dL
    a = organ.alerts(f)
    assert [x.key for x in a] == ["organ:kidney:egfr:category"]
    assert a[0].consequence == 2 and a[0].threshold.kind == GUIDELINE and "G4" in a[0].what


def test_no_sex_or_birth_year_gives_no_egfr():
    k = organ.kidney(make(lab("Creatinine", 1.0, "mg/dL", "2026-01-10"), profile={}))
    assert k["egfr"] is None and "sex" in k["reason"] and k["category"] is None


def test_albi_from_values_in_other_units():
    """10 umol/L bilirubin and 4.5 g/dL albumin: -3.165, grade 1 (Johnson 2015)."""
    f = make(lab("Bilirubin (total)", 10, "µmol/L", "2026-02-01"),
             lab("Albumin", 45, "g/L", "2026-02-05"))
    li = organ.liver(f)
    assert round(li["albi"]["score"], 3) == -3.165 and li["albi"]["group"] == "grade 1"
    text = next(x for x in organ.findings(f) if x.key == "organ:liver:albi")
    assert text.evidence == OBSERVED and "derived in hepatocellular carcinoma" in text.text
    assert "outside the score's derivation" in text.text
    assert "INR or prothrombin time" in li["child_pugh_missing"]
    assert organ.alerts(f) == []


def test_albi_in_its_own_cancer_has_no_alert_either():
    f = make(lab("Bilirubin (total)", 2.0, "mg/dL", "2026-02-01"),
             lab("Albumin", 2.8, "g/dL", "2026-02-01"), cancer="hepatocellular carcinoma")
    li = organ.liver(f)
    assert li["in_scope"] and li["albi"]["group"] == "grade 3" and organ.alerts(f) == []
    assert "outside" not in next(x.text for x in organ.findings(f) if x.key == "organ:liver:albi")


def test_albi_needs_values_within_14_days():
    li = organ.liver(make(lab("Bilirubin (total)", 0.6, "mg/dL", "2026-01-01"),
                          lab("Albumin", 4.0, "g/dL", "2026-01-16")))
    assert li["albi"] is None and "14 days" in li["why"]
    assert organ.liver(make())["why"] == "the file holds no dated bilirubin and albumin"


def test_albi_takes_the_latest_pair():
    li = organ.liver(make(lab("Bilirubin (total)", 0.6, "mg/dL", "2026-01-01"),
                          lab("Albumin", 4.0, "g/dL", "2026-01-02"),
                          lab("Bilirubin (total)", 2.0, "mg/dL", "2026-05-01"),
                          lab("Albumin", 3.0, "g/dL", "2026-05-03")))
    assert li["bilirubin"]["date"] == "2026-05-01" and li["albumin"]["date"] == "2026-05-03"


def test_hys_pattern_on_one_date_is_an_alert_of_consequence_3():
    f = make(tx(), *liver_labs("2026-02-01"))
    tid = f.active[0].id
    a = [x for x in organ.alerts(f) if x.key.startswith("organ:liver:hys")]
    assert len(a) == 1 and a[0].key == f"organ:liver:hys:{tid}" and a[0].consequence == 3
    assert "asks for review of other causes" in a[0].what and a[0].threshold.kind == GUIDELINE
    w = organ.liver_injury(f)[0]
    assert w["screen"]["score"] == 3 and w["edish"]["at"] == 4 and w["edish"]["bilirubin"] == 2.5
    finding = next(x for x in organ.findings(f) if x.key == f"organ:liver:hys:{tid}")
    assert "met on one date" in finding.text and "not assessed" in finding.text
    assert "confirmed" not in finding.text
    assert organ.review(f) == []


def test_raised_alp_means_no_alert():
    f = make(tx(), *liver_labs("2026-02-01", alp=300))
    assert organ.alerts(f) == []
    assert "not met" in next(x.text for x in organ.findings(f) if ":hys:" in x.key)


def test_values_paired_within_30_days_are_for_review_not_an_alert():
    f = make(tx(), *liver_labs("2026-02-01", bili_day="2026-02-20"))
    assert organ.alerts(f) == []
    lines = organ.review(f)
    assert len(lines) == 1 and "met within 30 days" in lines[0]["text"]
    assert organ.HYS_DAYS_SOURCE.kind == PLACEHOLDER
    far = make(tx(), *liver_labs("2026-02-01", bili_day="2026-03-15"))
    assert organ.review(far) == [] and organ.alerts(far) == []


def test_values_before_the_window_do_not_count():
    f = make(tx("2026-03-01"), *liver_labs("2026-02-01"))
    w = organ.liver_injury(f)[0]
    assert w["peaks"]["ALT"] is None and organ.alerts(f) == []
    assert "cannot be assessed" in next(x.text for x in organ.findings(f) if ":hys:" in x.key)


def test_each_window_has_its_own_key():
    f = make(tx("2026-01-01"), tx("2026-01-01", name="Synthetic drug B"),
             *liver_labs("2026-02-01"))
    keys = [x.key for x in organ.findings(f)] + [a.key for a in organ.alerts(f)]
    assert len([k for k in keys if ":hys:" in k]) == 4
    assert len(set(x.key for x in organ.findings(f))) == len(organ.findings(f))


def test_no_treatment_no_screen():
    f = make(*liver_labs("2026-02-01"))
    assert organ.liver_injury(f) == [] and organ.alerts(f) == []
    assert not any(":hys:" in x.key for x in organ.findings(f))


def test_a_value_without_an_upper_limit_is_left_out_and_counted():
    f = make(tx(), *liver_labs("2026-02-01"))
    alt = next(e for e in f.entries if e.name == "ALT")
    bare = replace(f, entries=tuple(replace(e, details={**e.details, "high": None})
                                    if e.id == alt.id else e for e in f.entries))
    w = organ.liver_injury(bare)[0]
    assert w["no_limit"] == 1 and w["peaks"]["ALT"] is None and organ.alerts(bare) == []
    assert "1 value without an upper limit left out" in organ.findings(bare)[-1].text


def test_a_withdrawn_value_and_an_earlier_version():
    f = make(tx(), *liver_labs("2026-02-01"))
    alt = next(e for e in f.entries if e.name == "ALT")
    gone = add_version(f, withdraw=[alt.id], event="withdrawn", now=NOW)
    assert organ.alerts(gone) == [] and organ.alerts(f)
    assert organ.alerts(gone.at(2))  # the report as it was
    assert organ.alerts(make(tx()).at(1)) == []


def test_hand_edited_details_never_raise():
    f = make(tx(), *liver_labs("2026-02-01"), lab("Creatinine", 1.0, "mg/dL", "2026-02-01"),
             lab("Albumin", 4.0, "g/dL", "2026-02-01"))
    odd = [{"value": "x"}, {"value": 1.0, "unit": "furlongs", "high": "y"}, "not a dict",
           {"value": float("nan"), "high": float("inf")}, {}]
    for i, details in enumerate(odd):
        bad = replace(f, entries=tuple(replace(e, details=details) if e.kind == "lab" and
                                       j % len(odd) == i else e
                                       for j, e in enumerate(f.entries)))
        organ.findings(bad), organ.alerts(bad), organ.summary(bad), organ.review(bad)
    bad_date = replace(f, entries=tuple(replace(e, date="2026-13-45") if e.kind == "lab" else e
                                        for e in f.entries))
    assert organ.alerts(bad_date) == []


def test_relative_dates_show_day_numbers():
    f = add_version(new_file("SYN-ORG-2", "Synthetic", "breast", kind="synthetic",
                             dates="relative", now=NOW),
                    [tx("2000-01-01"), *liver_labs("2000-02-01")], now=NOW)
    a = next(x for x in organ.alerts(f) if ":hys:" in x.key)
    assert "day 31" in a.what


def test_no_text_recommends_or_names_a_dose():
    files = [make(tx(), *liver_labs("2026-02-01")),
             make(tx(), *liver_labs("2026-02-01", bili_day="2026-02-20")),
             make(lab("Creatinine", 3.0, "mg/dL", "2026-03-10"),
                  lab("Creatinine", 2.0, "mg/dL", "2026-02-10"),
                  lab("Creatinine", 1.5, "mg/dL", "2026-01-10"),
                  lab("Bilirubin (total)", 2.0, "mg/dL", "2026-02-01"),
                  lab("Albumin", 2.8, "g/dL", "2026-02-01"))]
    for f in files:
        for t in texts(f) + [x["text"] for x in organ.review(f)] + [organ.summary(f)["headline"]]:
            assert not ADVICE.search(t), (ADVICE.search(t), t)
    for m in organ.methods():
        assert not ADVICE.search(m["rule"]), m["rule"]
    assert scales.HYS_SOURCE.kind == GUIDELINE
