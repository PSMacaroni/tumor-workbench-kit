from dataclasses import replace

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
