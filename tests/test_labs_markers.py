"""The marker rules (labs_markers). Every file here is hand-written and plainly synthetic; day 0
is the start of treatment, 2026-01-01."""

from dataclasses import replace
from datetime import date, timedelta

import pytest

from tumorkit.model import GUIDELINE, OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import labs, labs_markers

NOW = "2026-01-01T00:00:00+00:00"
UNITS = {"PSA": "ng/mL", "CA-125": "U/mL", "M-protein": "g/dL", "BCR-ABL1": "% IS"}


def day(n):
    return (date(2026, 1, 1) + timedelta(days=n)).isoformat()


def lab(analyte, n, v, unit=None, high=None):
    unit = UNITS[analyte] if unit is None else unit
    return Entry(kind="lab", name=analyte, date=day(n), workbench="labs", result=f"{v} {unit}",
                 details={"analyte": analyte, "value": v, "unit": unit, "low": None,
                          "high": high, "ref_source": "the lab report" if high else "",
                          "ref_cite": "", "known": True, "reported": f"{v} {unit}"})


def start(n=0):
    return Entry(kind="treatment", name="Synthetic drug", date=day(n), details={})


def make(cancer, entries, treated=True):
    f = new_file("SYN-M-001", "Synthetic marker patient", cancer, kind="synthetic", now=NOW)
    return add_version(f, ([start()] if treated else []) + list(entries), "synthetic", now=NOW)


def series(analyte, cancer, values, high=None, treated=True):
    """``values``: (day, value) pairs."""
    return make(cancer, [lab(analyte, n, v, high=high) for n, v in values], treated)


def row(f, name):
    return next(r for r in labs_markers.assess(f) if r["rule"].name == name)


# --- which rules apply ---------------------------------------------------------------------------

def test_each_rule_applies_only_to_the_cancers_its_source_covers():
    assert [r.name for r in labs_markers.rules_for("breast")] == ["EGTM breast"]
    assert {r.name for r in labs_markers.rules_for("prostate")} == {
        "PCWG3 PSA after decline", "PCWG3 PSA no decline"}
    assert len(labs_markers.rules_for("ovarian")) == 4
    assert [r.name for r in labs_markers.rules_for("multiple myeloma")] == ["IMWG M-protein"]
    assert len(labs_markers.rules_for("chronic myeloid leukemia")) == 3
    assert labs_markers.rules_for("colorectal") == []
    for r in labs_markers.RULES:
        assert r.what in labs_markers.WHATS and r.reference in (*labs_markers.REFERENCES, None)
        assert r.read_in.startswith(("primary: ", "secondary: "))
        assert r.source.cite and r.says and r.asks and all(c == c.lower() for c in r.cancers)
        assert r.absolute is None or r.unit        # an absolute threshold has a unit


def test_a_file_of_another_cancer_gets_no_marker_rule():
    f = series("PSA", "colorectal", [(-7, 10), (28, 4), (112, 6), (133, 6.5)])
    assert labs_markers.assess(f) == [] and labs_markers.doubling_inputs(f) is None
    assert not [x for x in labs.WORKBENCH.findings(f) if ":marker:" in x.key]
    assert labs.WORKBENCH.alerts(f) == []


def test_a_rule_with_no_value_of_its_marker_says_so():
    [r1, r2] = labs_markers.assess(make("prostate", []))
    assert r1["status"] == "cannot be assessed" and "no dated PSA value" in r1["reason"]


# --- EGTM, breast: what it found before ----------------------------------------------------------

def breast(values):
    return make("breast", [lab("CA 15-3", 30 * i, v, "U/mL", 30.0) for i, v in enumerate(values)],
                treated=False)


def test_the_egtm_rule_finds_what_it_found_and_keeps_its_key():
    """28 then 44 U/mL (interval below 30): +57 percent, above the interval: met, and a month
    later a second specimen is still to come. 20 then 24: +20 percent: not met."""
    [r] = labs_markers.assess(breast([28, 44]))
    assert r["status"] == "met, not confirmed" and round(r["change_pct"]) == 57
    assert r["reference"]["entry_id"] == "e0001" and r["values"][0]["entry_id"] == "e0002"
    assert "second specimen within a month" in r["reason"]
    assert row(breast([20, 24]), "EGTM breast")["status"] == "not met"
    assert row(breast([20, 26]), "EGTM breast")["status"] == "not met"   # +30 but below 30
    assert row(breast([28]), "EGTM breast")["status"] == "cannot be assessed"
    keys = [x.key for x in labs.WORKBENCH.findings(breast([28, 44]))]
    assert keys == ["labs:CA 15-3:latest", "labs:CA 15-3:rise:EGTM breast"]  # no marker key
    egtm = labs_markers.RULES[0]
    assert labs.RULES[0] == labs.RiseRule(egtm.analytes, egtm.pct, egtm.needs_above_interval,
                                          egtm.source, egtm.cancers, egtm.asks, egtm.name)


def test_the_two_synthetic_patients():
    from tumorkit import synthetic

    b, crc = synthetic.build()
    rows = labs_markers.assess(b)
    assert {r["rule"].name for r in rows} == {"EGTM breast"}
    assert [r["status"] for r in rows if r["analyte"] == "CA 15-3"] == ["met, not confirmed"]
    assert labs_markers.assess(crc) == []        # no rule for colorectal cancer
    for f in (b, crc):
        assert labs_markers.findings_and_alerts(f) == ([], [])


# --- PCWG3, prostate -----------------------------------------------------------------------------

def after_decline(*later):
    """Baseline 10 ng/mL a week before the start, a fall to 6 and a nadir of 4.0 on day 56."""
    return series("PSA", "prostate", [(-7, 10), (28, 6), (56, 4.0), *later])


def test_pcwg3_after_a_decline_the_worked_example():
    """Nadir 4.0; 5.0 on day 84 is +25 percent but only +1.0 ng/mL: no. 6.0 on day 112 is +50
    percent and +2.0: met; 6.5 on day 133, 21 days later, confirms it; dated day 112."""
    r = row(after_decline((84, 5.0), (112, 6.0), (133, 6.5)), "PCWG3 PSA after decline")
    assert r["status"] == "met and confirmed" and r["event_date"] == day(112)
    assert r["reference"]["value"] == 4.0 and r["reference"]["date"] == day(56)
    assert [p["value"] for p in r["values"]] == [6.0, 6.5] and round(r["change_pct"]) == 50
    assert r["start"] == day(0) and round(r["lowest_pct"]) == -60


@pytest.mark.parametrize("v, met", [(5.9, False), (6.0, True)])     # +1.9 and +2.0 ng/mL
def test_pcwg3_the_absolute_two_ng_per_ml(v, met):
    r = row(after_decline((112, v), (140, v)), "PCWG3 PSA after decline")
    assert (r["status"] == "met and confirmed") is met


@pytest.mark.parametrize("v, met", [(12.49, False), (12.5, True)])  # +24.9 and +25.0 percent
def test_pcwg3_the_twenty_five_percent(v, met):
    f = series("PSA", "prostate", [(-7, 20), (56, 10.0), (112, v), (140, v)])
    assert (row(f, "PCWG3 PSA after decline")["status"] == "met and confirmed") is met


def test_pcwg3_confirmation_after_20_and_21_days():
    r20 = row(after_decline((112, 6.0), (132, 6.5)), "PCWG3 PSA after decline")
    assert r20["status"] == "met, not confirmed" and "at least 3 weeks later" in r20["reason"]
    assert row(after_decline((112, 6.0), (133, 6.5)),
               "PCWG3 PSA after decline")["status"] == "met and confirmed"


def test_pcwg3_a_rise_that_falls_back_is_not_confirmed_and_a_later_one_counts():
    r = row(after_decline((112, 6.0), (133, 4.5)), "PCWG3 PSA after decline")
    assert r["status"] == "not met" and "did not confirm it" in r["reason"]
    r = row(after_decline((112, 6.0), (133, 4.5), (200, 7.0), (221, 7.2)),
            "PCWG3 PSA after decline")
    assert r["status"] == "met and confirmed" and r["event_date"] == day(200)


def test_pcwg3_no_decline_counts_after_12_weeks():
    """Baseline 10, never below it: 13 (+30 percent, +3) on day 84 does not count (12 weeks,
    not after them); on day 85 it meets the row for no decline, which states no confirmation:
    "met", one value, never "confirmed"."""
    for n in (83, 84):
        early = series("PSA", "prostate", [(-7, 10), (n, 13)])
        assert row(early, "PCWG3 PSA no decline")["status"] == "not met"
    late = series("PSA", "prostate", [(-7, 10), (85, 13)])
    r = row(late, "PCWG3 PSA no decline")
    assert r["status"] == "met" and r["event_date"] == day(85)
    assert labs_markers.NO_CONFIRMATION in r["reason"] and "castration-resistant" in r["text"]
    [a] = [a for a in labs.WORKBENCH.alerts(late) if ":marker:" in a.key]
    assert a.trust == "moderate" and labs_markers.NO_CONFIRMATION in a.why_trust
    assert "confirmed" not in a.what
    other = row(late, "PCWG3 PSA after decline")
    assert other["status"] == "cannot be assessed" and "does not apply" in other["reason"]
    assert "does not apply" in row(after_decline(), "PCWG3 PSA no decline")["reason"]


def test_a_later_fall_never_unsays_an_event_met_before_it():
    """PSA 10, then 13 on day 90 (met, no decline before it), 13.5 on day 120, 9 on day 150:
    the event of day 90 stays."""
    f = series("PSA", "prostate", [(-7, 10), (90, 13), (120, 13.5), (150, 9)])
    r = row(f, "PCWG3 PSA no decline")
    assert r["status"] == "met" and r["event_date"] == day(90)
    after = row(f, "PCWG3 PSA after decline")
    assert after["status"] == "not met" and "first value below the baseline" in after["reason"]


def test_pcwg3_doubling_time_inputs():
    """2.0, 2.4, 2.9, 3.5 ng/mL at months 0 to 3: PSADT about 3.7 months (PCWG3 inputs met)."""
    f = series("PSA", "prostate", [(0, 2.0), (30, 2.4), (61, 2.9), (91, 3.5)], treated=False)
    d = labs_markers.doubling_inputs(f)
    assert d["meets"] and d["reason"] == "" and len(d["values"]) == 4 and d["days"] == 91
    assert round(d["fit"]["doubling_days"] / 30.4375, 1) == 3.7
    assert d["evidence"] == OBSERVED and "ng/dL" in d["note"]
    low = labs_markers.doubling_inputs(series("PSA", "prostate", [(0, 0.1), (30, 2.4), (61, 2.9)],
                                              treated=False))
    assert not low["meets"] and "at least 3" in low["reason"] and low["fit"] is None
    short = labs_markers.doubling_inputs(series("PSA", "prostate",
                                                [(0, 2.0), (20, 2.4), (55, 2.9)], treated=False))
    assert not short["meets"] and "8 weeks" in short["reason"]


# --- GCIG, ovarian -------------------------------------------------------------------------------

def ca125(values, high=35.0):
    return series("CA-125", "ovarian", values, high=high)


def test_gcig_response_the_worked_example():
    """Baseline 200 U/mL (upper limit 35) a week before; 90 on day 28 (-55 percent), 85 on day
    56: a response, confirmed and maintained 28 days, dated day 28."""
    r = row(ca125([(-7, 200), (28, 90), (56, 85)]), "GCIG CA-125 response")
    assert r["status"] == "met and confirmed" and r["event_date"] == day(28)
    assert row(ca125([(-7, 200), (28, 90), (55, 85)]),
               "GCIG CA-125 response")["status"] == "met, not confirmed"   # 27 days
    # a value more than 10 percent above the one before breaks it (99 is the most after 90):
    # day 28 is not confirmed, and day 42 waits for its own confirmation
    broken = row(ca125([(-7, 200), (28, 90), (42, 100), (56, 85)]), "GCIG CA-125 response")
    assert broken["status"] == "met, not confirmed" and broken["event_date"] == day(42)
    assert row(ca125([(-7, 200), (28, 90), (42, 99), (56, 85)]),
               "GCIG CA-125 response")["status"] == "met and confirmed"


def test_gcig_response_needs_a_raised_baseline_within_two_weeks():
    low = row(ca125([(-7, 69), (28, 20), (56, 15)]), "GCIG CA-125 response")
    assert low["status"] == "cannot be assessed" and "2 times" in low["reason"]
    assert row(ca125([(-7, 70), (28, 30), (56, 25)]),
               "GCIG CA-125 response")["status"] == "met and confirmed"   # 2 x 35 exactly
    early = row(ca125([(-15, 200), (28, 90), (56, 85)]), "GCIG CA-125 response")
    assert early["status"] == "cannot be assessed" and "no baseline" in early["reason"]
    no_uln = row(ca125([(-7, 200), (28, 90), (56, 85)], high=None), "GCIG CA-125 response")
    assert no_uln["status"] == "cannot be assessed" and "none stated" in no_uln["reason"]


def test_gcig_progression_twice_the_nadir_on_two_occasions_a_week_apart():
    """Raised and never normal: baseline 300, nadir 100 on day 28, 200 on day 56 (twice the
    nadir); a second value 6 days later does not confirm it yet, 7 days later does."""
    six = row(ca125([(-7, 300), (28, 100), (56, 200), (62, 210)]), "GCIG CA-125 B")
    assert six["status"] == "met, not confirmed"
    seven = row(ca125([(-7, 300), (28, 100), (56, 200), (63, 210)]), "GCIG CA-125 B")
    assert seven["status"] == "met and confirmed" and seven["event_date"] == day(56)
    assert row(ca125([(-7, 300), (28, 100), (56, 199), (63, 210)]),
               "GCIG CA-125 B")["status"] != "met and confirmed"
    for name in ("GCIG CA-125 A", "GCIG CA-125 C"):
        assert "does not apply" in row(ca125([(-7, 300), (28, 100)]), name)["reason"]


def test_gcig_progression_takes_the_last_pretreatment_value_however_early():
    """The two-week window is the response row's; the progression rows take the last value
    before the start, here 20 days before it."""
    f = ca125([(-20, 300), (28, 100), (56, 200), (63, 210)])
    assert row(f, "GCIG CA-125 B")["status"] == "met and confirmed"
    assert "no baseline" in row(f, "GCIG CA-125 response")["reason"]


def test_gcig_a_later_normal_value_never_unsays_group_b():
    f = ca125([(-7, 300), (28, 100), (56, 200), (63, 210), (100, 30)])
    b = row(f, "GCIG CA-125 B")
    assert b["status"] == "met and confirmed" and b["event_date"] == day(56)


def test_gcig_progression_twice_the_upper_limit():
    """C, normal before: baseline 20; 70 (2 x 35) on day 56 and 75 on day 63. A, raised then
    normal: baseline 100, 30 on day 28, then 70 and 72 a week apart."""
    c = row(ca125([(-7, 20), (28, 15), (56, 70), (63, 75)]), "GCIG CA-125 C")
    assert c["status"] == "met and confirmed" and c["reference"]["value"] == 35.0
    assert row(ca125([(-7, 20), (56, 69), (63, 75)]), "GCIG CA-125 C")["status"] != \
        "met and confirmed"
    a = row(ca125([(-7, 100), (28, 30), (56, 70), (63, 72)]), "GCIG CA-125 A")
    assert a["status"] == "met and confirmed" and a["event_date"] == day(56)


# --- IMWG, myeloma -------------------------------------------------------------------------------

def mprotein(values):
    return series("M-protein", "multiple myeloma", values)


def test_imwg_a_rise_of_0_4_and_0_5_g_per_dl_over_the_nadir():
    """Baseline 3.0 g/dL, nadir 1.0 on day 56: 1.4 (+40 percent, +0.4) does not meet it; 1.5
    (+0.5) does, and the next value, 1.6, confirms it."""
    no = row(mprotein([(-7, 3.0), (56, 1.0), (84, 1.4), (112, 1.45)]), "IMWG M-protein")
    assert no["status"] == "not met" and round(no["lowest_pct"]) == -67
    yes = row(mprotein([(-7, 3.0), (56, 1.0), (84, 1.5), (112, 1.6)]), "IMWG M-protein")
    assert yes["status"] == "met and confirmed" and yes["event_date"] == day(84)
    once = row(mprotein([(-7, 3.0), (56, 1.0), (84, 1.5), (112, 1.1)]), "IMWG M-protein")
    assert once["status"] == "not met"                    # the next assessment does not meet it
    assert "immunofixation" in labs_markers.RULES[7].asks


def test_imwg_one_g_per_dl_is_enough_when_the_lowest_value_was_5():
    """IMWG 2016: a rise of 1 g/dL is enough when the lowest value was 5 g/dL or more. Nadir
    5.0, then 6.0 (+20 percent) meets it; a nadir of 4.5 (start 5.0), then 5.5 (+22 percent),
    does not; nor a nadir of 4.99."""
    big = row(mprotein([(-7, 6.0), (56, 5.0), (84, 6.0), (112, 6.1)]), "IMWG M-protein")
    assert big["status"] == "met and confirmed"
    low = row(mprotein([(-7, 5.0), (56, 4.5), (84, 5.5), (112, 5.6)]), "IMWG M-protein")
    assert low["status"] == "not met"
    edge = row(mprotein([(-7, 6.0), (56, 4.99), (84, 5.99), (112, 6.1)]), "IMWG M-protein")
    assert edge["status"] == "not met"
    assert "2016" in labs_markers.IMWG.cite and "secondary source" in labs_markers.IMWG.cite


# --- ELN, CML ------------------------------------------------------------------------------------

def bcr(values):
    return series("BCR-ABL1", "chronic myeloid leukemia", values)


def test_eln_3_months_12_then_8_percent_is_a_warning_not_failure():
    r = row(bcr([(91, 12.0), (140, 8.0)]), "ELN 3 months")
    assert r["status"] == "not met" and r["category"] == "warning"
    [a] = [x for x in labs.WORKBENCH.alerts(bcr([(91, 12.0), (140, 8.0)]))
           if x.key == "labs:BCR-ABL1:marker:ELN 3 months"]
    assert a.trust == "moderate" and "1 to 3 months later" in a.why_trust
    assert "One recorded value, not confirmed:" in a.why_trust and "not yet" not in a.why_trust
    assert f"not confirmed as failure: 8 % IS on {day(140)} is not above 10 % IS, 49 days later" \
        in r["reason"]
    late = row(bcr([(91, 11.0), (183, 11.0)]), "ELN 3 months")   # 92 days: outside 1-3 months
    assert late["category"] == "warning" and late["confirmation"] == "broken"
    assert f"11 % IS on {day(183)} is 92 days later, after the 30 to 91 day window" in \
        late["reason"]
    soon = row(bcr([(91, 12.0), (105, 9.0)]), "ELN 3 months")
    assert f"9 % IS on {day(105)} is not above 10 % IS, 14 days later" in soon["reason"]
    waiting = row(bcr([(91, 12.0)]), "ELN 3 months")
    assert waiting["confirmation"] == "pending" and "(none yet)" in waiting["reason"]
    failure = row(bcr([(91, 12.0), (140, 11.0)]), "ELN 3 months")
    assert failure["category"] == "failure" and len(failure["values"]) == 2
    assert row(bcr([(91, 12.0), (190, 11.0)]), "ELN 3 months")["category"] == "warning"
    ok = row(bcr([(91, 10.0)]), "ELN 3 months")
    assert ok["status"] == "met" and ok["category"] == "optimal"
    assert row(bcr([(91, 10.01)]), "ELN 3 months")["category"] == "warning"
    six = row(bcr([(182, 0.5)]), "ELN 6 months")
    assert six["status"] == "met" and labs_markers.NO_CONFIRMATION in six["reason"]
    # 12 percent, 11 percent 14 days later, then 9: the 9 breaks it before 30 days (placeholder)
    assert row(bcr([(91, 12.0), (105, 11.0), (140, 9.0)]), "ELN 3 months")["category"] == \
        "warning"


@pytest.mark.parametrize("name, n, v, category", [
    ("ELN 6 months", 182, 1.0, "optimal"), ("ELN 6 months", 182, 1.01, "warning"),
    ("ELN 6 months", 182, 10.0, "warning"), ("ELN 6 months", 182, 10.01, "failure"),
    ("ELN 12 months", 365, 0.1, "optimal"), ("ELN 12 months", 365, 0.11, "warning"),
    ("ELN 12 months", 365, 1.0, "warning"), ("ELN 12 months", 365, 1.01, "failure")])
def test_eln_each_threshold(name, n, v, category):
    assert row(bcr([(n, v)]), name)["category"] == category


def test_eln_the_value_nearest_the_milestone_within_30_days():
    r = row(bcr([(170, 5.0), (190, 0.5)]), "ELN 6 months")
    assert r["values"][0]["date"] == day(190) and r["category"] == "optimal"
    far = row(bcr([(91, 5.0), (230, 0.5)]), "ELN 6 months")
    assert far["status"] == "cannot be assessed" and "within 30 days of day 182" in far["reason"]


# --- findings, alerts, methods -------------------------------------------------------------------

def test_a_rule_met_is_an_observed_finding_and_an_alert_by_the_marker_rule():
    f = after_decline((112, 6.0), (133, 6.5))
    [x] = [x for x in labs.WORKBENCH.findings(f) if ":marker:" in x.key]
    assert x.key == "labs:PSA:marker:PCWG3 PSA after decline" and x.evidence == OBSERVED
    assert x.entry_ids == ("e0005", "e0006") and x.detail["read_in"].startswith("primary: ")
    assert "by the marker rule" in x.text and "PCWG3" in x.text
    [a] = [a for a in labs.WORKBENCH.alerts(f) if a.key == x.key]
    assert a.consequence == 2 and a.trust == "strong" and a.threshold.kind == GUIDELINE
    assert a.opens == ("labs", "e0005") and a.date == day(112)
    assert "not a radiological finding" in a.what
    pending = after_decline((112, 6.0))
    [a] = [a for a in labs.WORKBENCH.alerts(pending) if ":marker:" in a.key]
    assert a.trust == "moderate" and "PCWG3 asks for a second value at least 3 weeks" in \
        a.why_trust
    gcig = ca125([(-7, 200), (28, 90), (56, 85)])
    [x] = [x for x in labs.WORKBENCH.findings(gcig) if ":marker:" in x.key]
    assert x.detail["read_in"].startswith("secondary: ") and "response (GCIG)" in x.text
    for g in (f, pending, gcig):
        for t in [y.text for y in labs.WORKBENCH.findings(g)] + [
                y.what + y.why_trust for y in labs.WORKBENCH.alerts(g)]:
            assert not any(w in t for w in ("progressed", "responded", "should", "recommend"))


def test_methods_list_every_rule_with_its_source_cancers_and_where_it_was_read():
    rows = labs.WORKBENCH.methods()
    for r in labs_markers.RULES[1:]:
        [m] = [m for m in rows if m["rule"].startswith(f"{r.name}:")]
        assert m["source"] is r.source and r.cancers[0] in m["applies_to"]
        assert ("secondary source" in m["rule"]) == r.read_in.startswith("secondary")
    assert any(m["source"] is labs_markers.ELN_SAMPLE for m in rows)
    assert labs_markers.ELN_SAMPLE.kind == "placeholder"


# --- outside input -------------------------------------------------------------------------------

def test_values_in_two_units_are_converted_or_the_rule_says_why_not():
    f = make("multiple myeloma", [lab("M-protein", -7, 30.0, "g/L"), lab("M-protein", 56, 1.0),
                                  lab("M-protein", 84, 1.5), lab("M-protein", 112, 16.0, "g/L")])
    r = row(f, "IMWG M-protein")
    assert r["status"] == "met and confirmed" and r["values"][1]["value"] == 1.6
    psa = make("prostate", [lab("PSA", -7, 10, "µg/L"), lab("PSA", 85, 13)])
    assert row(psa, "PCWG3 PSA no decline")["status"] == "met"
    odd = make("prostate", [lab("PSA", -7, 10, "furlongs"), lab("PSA", 85, 13)])
    r = row(odd, "PCWG3 PSA no decline")
    assert r["status"] == "cannot be assessed" and "furlongs" in r["reason"]


def test_no_treatment_recorded_means_the_rule_cannot_be_assessed():
    f = series("PSA", "prostate", [(-7, 10), (85, 13)], treated=False)
    for r in labs_markers.assess(f):
        assert r["status"] == "cannot be assessed" and "no dated line of therapy" in r["reason"]
        assert "start of a line of therapy" in r["reason"]
    assert labs.WORKBENCH.alerts(f) == []


def course(name, n):
    return Entry(kind="treatment", name=name, date=day(n), details={})


def test_a_drug_given_alongside_starts_no_line_and_a_new_line_keeps_the_earlier_event():
    """PSA met and confirmed on days 112 and 133. Dexamethasone on day 140 is given alongside:
    nothing changes. Docetaxel on day 140 starts a new line: the first line's event stays, with
    its line's start in its key, and only the new line can raise an alert."""
    first = after_decline((112, 6.0), (133, 6.5))
    beside = add_version(first, [course("Dexamethasone", 140), lab("PSA", 150, 7.0)], "v",
                         now=NOW)
    assert row(beside, "PCWG3 PSA after decline")["status"] == "met and confirmed"
    new = add_version(first, [course("Docetaxel", 140), lab("PSA", 130 + 40, 7.0)], "v", now=NOW)
    rows = [r for r in labs_markers.assess(new) if r["rule"].name == "PCWG3 PSA after decline"]
    old, latest = rows
    assert old["start"] == day(0) and not old["latest"] and old["status"] == "met and confirmed"
    assert latest["start"] == day(140) and latest["latest"]
    keys = [x.key for x in labs.WORKBENCH.findings(new) if ":marker:" in x.key]
    assert f"labs:PSA:marker:PCWG3 PSA after decline:{day(0)}" in keys
    assert not [a for a in labs.WORKBENCH.alerts(new) if a.key.endswith(day(0))]


def test_a_date_that_is_not_iso_and_a_huge_value_are_left_out_with_a_reason():
    f = series("PSA", "prostate", [(-7, 10), (28, 4), (112, 6.0), (133, 6.5), (140, 7)])
    bad = {"e0005": {"date": "2026-13-45"}, "e0006": {"value": 10 ** 400}}
    odd = replace(f, entries=tuple(
        replace(e, date=bad[e.id]["date"]) if "date" in bad.get(e.id, {})
        else replace(e, details={**e.details, **bad[e.id]}) if e.id in bad else e
        for e in f.entries))
    for date_text in ("2026-13-45", "day 10", "2026-01-01T10:00"):
        g = replace(odd, entries=tuple(replace(e, date=date_text) if e.id == "e0005" else e
                                       for e in odd.entries))
        r = row(g, "PCWG3 PSA after decline")
        assert "2 values of PSA left out" in r["reason"]
        labs.WORKBENCH.findings(g)
        labs.WORKBENCH.alerts(g)
    assert {x["entry_id"] for x in labs.left_out(odd)} == {"e0005", "e0006"}
    assert "e0006" not in [p["entry_id"] for p in labs.series(odd)["PSA"]]


def test_ten_thousand_values_are_assessed_in_under_a_second():
    import time

    f = series("PSA", "prostate", [(-7, 10)])
    many = tuple(replace(lab("PSA", n, 10), id=f"e{n + 10:05d}") for n in range(1, 10_001))
    big = replace(f, entries=f.entries + many,
                  versions=f.versions + (replace(f.versions[-1], n=3,
                                                 entry_ids=tuple(e.id for e in many)),))
    t = time.perf_counter()
    rows = labs_markers.assess(big)
    assert time.perf_counter() - t < 1.0 and [r["status"] for r in rows] == [
        "cannot be assessed", "not met"]


# --- fix round 2 ---------------------------------------------------------------------------------

def test_an_optimal_3_month_value_says_the_criteria_state_no_confirmation():
    r = row(bcr([(91, 5.0)]), "ELN 3 months")
    assert r["status"] == "met" and r["category"] == "optimal"
    assert labs_markers.NO_CONFIRMATION in r["reason"]


def test_a_new_line_with_no_value_yet_is_the_latest_window():
    """PSA met and confirmed in line 1 (days 112 and 133); cabazitaxel starts line 2 on day 150
    with no PSA since: line 1 moves to its dated key and raises no alert."""
    first = after_decline((112, 6.0), (133, 6.5))
    g = add_version(first, [course("Cabazitaxel", 150)], "v", now=NOW)
    old, latest = [r for r in labs_markers.assess(g) if r["rule"].name == "PCWG3 PSA after decline"]
    assert old["status"] == "met and confirmed" and not old["latest"]
    assert latest["start"] == day(150) and latest["status"] == "not met"
    assert "no value after the line's start to compare yet" in latest["reason"]
    keys = [x.key for x in labs.WORKBENCH.findings(g) if ":marker:" in x.key]
    assert keys == [f"labs:PSA:marker:PCWG3 PSA after decline:{day(0)}"]
    assert not [a for a in labs.WORKBENCH.alerts(g) if ":marker:" in a.key]


def test_the_castration_resistant_clause_is_left_out_where_the_cancer_names_it():
    values = [(-7, 10), (85, 13)]
    assert "does not say whether" in row(series("PSA", "prostate", values),
                                         "PCWG3 PSA no decline")["text"]
    for name in labs_markers.CRPC:
        r = row(series("PSA", name, values), "PCWG3 PSA no decline")
        assert "does not say whether" not in r["text"] and r["status"] == "met"


def test_a_limit_left_out_is_counted_where_the_rule_uses_it():
    f = ca125([(-7, 300), (28, 100), (56, 200), (63, 210)])
    odd = replace(f, entries=tuple(replace(e, details={**e.details, "high": float("nan")})
                                   if e.id == "e0002" else e for e in f.entries))
    r = row(odd, "GCIG CA-125 A")
    assert r["status"] == "cannot be assessed" and "1 limit of CA-125 left out" in r["reason"]


def test_an_undated_value_is_counted_as_left_out():
    f = add_version(after_decline((112, 6.0)), [replace(lab("PSA", 0, 9.0), date=None)], "v",
                    now=NOW)
    assert "1 value with no date left out" in row(f, "PCWG3 PSA after decline")["reason"]


def test_the_pretreatment_value_is_given_with_its_date_and_age():
    r = row(after_decline((112, 6.0), (133, 6.5)), "PCWG3 PSA after decline")
    assert f"the pretreatment value is 10 ng/mL on {day(-7)}, 7 days before the line's start" in \
        r["reason"]
    assert "however long before" in labs_markers.START_SOURCE.cite
    same_day = row(series("PSA", "prostate", [(0, 10), (85, 13)]), "PCWG3 PSA no decline")
    assert f"the pretreatment value is 10 ng/mL on {day(0)}, on the line's start day" in \
        same_day["reason"] and "0 days" not in same_day["reason"]


@pytest.mark.parametrize("name", ["Prostate cancer (castration resistant)",
                                  "castration resistant prostate cancer",
                                  "Castration-Resistant  Prostate Cancer"])
def test_cancer_names_match_without_case_brackets_or_hyphens(name):
    r = row(series("PSA", name, [(-7, 10), (85, 13)]), "PCWG3 PSA no decline")
    assert r["status"] == "met" and "does not say whether" not in r["text"]
    assert labs_markers.doubling_inputs(series("PSA", name, [(0, 2.0)])) is not None


def test_the_imwg_row_states_the_kits_two_readings():
    text = labs_markers.RULES[7].text("multiple myeloma")
    assert "lowest confirmed response value" in text and "a path of its own" in text
    assert "usual" not in text


# --- fix round 4 ---------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["(breast)", "breast-"])
def test_the_rise_rule_and_the_marker_rule_match_an_odd_name_alike(name):
    f = make(name, [lab("CA 15-3", 30 * i, v, "U/mL", 30.0) for i, v in enumerate([28, 44])],
             treated=False)
    assert labs.rise_rules_for(f.cancer) == labs.RULES
    assert row(f, "EGTM breast")["status"] == "met, not confirmed"
    assert [a.key for a in labs.WORKBENCH.alerts(f)] == ["labs:CA 15-3:rise:EGTM breast"]


def test_the_marker_table_has_no_line_column_without_a_line():
    pytest.importorskip("streamlit")  # the page's module; the library-only run has no app extras
    from app.views import labs as view

    rows = view._marker_rows(breast([28, 44]), labs_markers.assess(breast([28, 44])))
    assert rows and all("Line from" not in r for r in rows)
    f = after_decline((112, 6.0))
    assert all("Line from" in r for r in view._marker_rows(f, labs_markers.assess(f)))


def test_a_confirmed_3_month_failure_gives_the_limit_its_unit():
    r = row(bcr([(91, 12.0), (140, 11.0)]), "ELN 3 months")
    assert f"confirmed above 10 % IS by 11 % IS on {day(140)}" in r["reason"]


def test_a_withdrawn_value_stops_counting_and_an_older_version_is_as_it_was():
    f = after_decline((112, 6.0), (133, 6.5))
    g = add_version(f, withdraw=["e0006"], event="wrong specimen", now=NOW)
    assert row(g, "PCWG3 PSA after decline")["status"] == "met, not confirmed"
    h = add_version(f, [lab("PSA", 160, 7.0)], "later", now=NOW)
    assert row(h.at(2), "PCWG3 PSA after decline") == row(f, "PCWG3 PSA after decline")
    assert labs_markers.assess(h.at(1)) == [row(h.at(1), "PCWG3 PSA after decline"),
                                            row(h.at(1), "PCWG3 PSA no decline")]
    assert row(h.at(1), "PCWG3 PSA after decline")["status"] == "cannot be assessed"


def test_hand_edited_details_do_not_crash():
    """Past the model's checks, as a file changed in memory could be."""
    f = make("prostate", [lab("PSA", -7, 10), lab("PSA", 28, 4), lab("PSA", 84, 13),
                          lab("PSA", 112, 13), lab("CA-125", 28, 90, high=35.0)])
    edits = {"e0002": {"unit": ["ng/mL"]}, "e0004": {"high": float("nan")},
             "e0006": {"unit": None}}
    odd = replace(f, entries=tuple(replace(e, details={**e.details, **edits.get(e.id, {})})
                                   for e in f.entries))
    no_date = replace(f, entries=tuple(replace(e, date=5) if e.kind == "treatment" else e
                                       for e in f.entries))
    assert row(odd, "PCWG3 PSA no decline")["status"] == "cannot be assessed"
    for g in (odd, no_date, replace(odd, cancer="ovarian")):
        labs_markers.assess(g)
        labs_markers.doubling_inputs(g)
        labs_markers.findings_and_alerts(g)
        labs.WORKBENCH.findings(g)
        labs.WORKBENCH.alerts(g)
