from dataclasses import replace

from tumorkit import timeline
from tumorkit.model import OBSERVED, Entry, Finding, add_version, new_file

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


def test_events_are_ordered_and_undated_come_last():                      # Review Focus 4
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        Entry(kind="event", name="undated"), replace(ca153(3, 20), name="b", date="2026-03-01"),
        Entry(kind="treatment", name="a", date="2026-01-01", end_date="2026-06-01")], "v",
        now=NOW)
    assert [e["name"] for e in timeline.events(f)] == ["a", "b", "undated"]
    assert [e["lane"] for e in timeline.events(f)] == ["Treatment", "Tests", "Events"]
    assert timeline.events(f)[0]["end_date"] == "2026-06-01"
    assert timeline.events(f)[0]["version"] == 2


def test_saved_evidence_is_not_an_event_on_the_timeline():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        Entry(kind="event", name="Diagnosis", date="2026-01-05"),
        Entry(kind="evidence", name="Synthetic evidence",
              details={"source": "CIViC", "ref": "EID1", "statement": "Synthetic statement."})],
        "v", now=NOW)
    assert [e["kind"] for e in timeline.events(f)] == ["event"]
    assert [e["kind"] for e in timeline.events(f, include_withdrawn=True)] == ["event"]


def test_withdrawn_entries_are_left_out_unless_asked_for():
    g = add_version(breast_file([28, 44]), withdraw=["e0001"], event="wrong specimen", now=NOW)
    assert [e["entry_id"] for e in timeline.events(g)] == ["e0002"]
    rows = timeline.events(g, include_withdrawn=True)
    assert [(e["entry_id"], e["withdrawn"]) for e in rows] == [("e0001", True), ("e0002", False)]


def test_diff_reports_what_changed_between_two_versions():
    g = add_version(breast_file([28]), [ca153(2, 44)], "next value", now=NOW)
    d = timeline.diff(g, 2, 3)
    assert len(d["entries_added"]) == 1
    assert [x["after"].key for x in d["findings_changed"]] == ["labs:CA 15-3:latest"]
    assert d["findings_changed"][0]["delta"] == 16 and [a.rule for a in d["alerts_raised"]]
    assert [x.key for x in d["findings_added"]] == ["labs:CA 15-3:rise:EGTM breast"]
    assert timeline.diff(g, 3, 3)["entries_added"] == [] and timeline.summary_line(d)


def test_diff_of_a_version_with_itself_is_empty():
    g = add_version(breast_file([28, 44]), profile={"stage": "II"}, now=NOW)
    d = timeline.diff(g, 3, 3)
    assert all(d[k] in ([], {}) for k in d if k not in ("a", "b"))
    assert "no change" in timeline.summary_line(d)


def test_diff_names_withdrawn_entries_and_profile_fields():
    g = add_version(breast_file([28, 44]), withdraw=["e0002"], profile={"stage": "II"}, now=NOW)
    d = timeline.diff(g, 2, 3)
    assert [e.id for e in d["entries_withdrawn"]] == ["e0002"] and d["entries_added"] == []
    assert d["profile_changed"] == {"stage": {"before": None, "after": "II"}}
    assert [a.rule for a in d["alerts_cleared"]] and d["alerts_raised"] == []
    assert timeline.diff(g, 3, 2) == d   # always forward in time, whatever the order given


def doc(day, grade):
    return Entry(kind="pathology", name="pathology report", date=day, workbench="documents",
                 details={"doc_type": "pathology report", "text": f"Grade {grade}.",
                          "facts": [{"name": "grade", "value": grade,
                                     "sentence": f"Grade {grade}."}],
                          "pages": 1, "attachment": None, "queued_reason": ""})


def test_an_alert_that_stays_raised_is_neither_raised_nor_cleared():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW),
                    [doc("2026-01-12", "2"), doc("2026-02-03", "3")], "two reports", now=NOW)
    g = add_version(f, [doc("2026-03-01", "3")], "a third report", now=NOW)
    d = timeline.diff(g, 2, 3)
    assert d["alerts_raised"] == [] and d["alerts_cleared"] == []
    # the documents workbench's two findings, and the same disagreement read across tests
    assert [x["after"].key for x in d["findings_changed"]] == [
        "doc:grade", "doc:grade:conflict", "crosstest:doc-vs-doc:grade"]


def changed(monkeypatch, before, after):
    """The one changed finding when a finding's detail goes from ``before`` to ``after``."""
    def fake(file):
        detail = {2: before, 3: after}[len(file.versions)]
        return [Finding("risk", f"risk {detail}", OBSERVED, detail=detail)]
    monkeypatch.setattr(timeline, "all_findings", fake)
    monkeypatch.setattr(timeline, "all_alerts", lambda file: [])
    g = add_version(breast_file([28]), [ca153(2, 44)], now=NOW)
    [c] = timeline.diff(g, 2, 3)["findings_changed"]
    return c


def test_a_change_is_weighed_against_its_stated_uncertainty(monkeypatch):
    c = changed(monkeypatch, {"value": 1.0, "uncertainty": 0.2}, {"value": 1.5,
                                                                  "uncertainty": 0.2})
    assert c["delta"] == 0.5 and c["beyond_uncertainty"] is True
    c = changed(monkeypatch, {"value": 1.0, "uncertainty": 0.6}, {"value": 1.5})
    assert c["delta"] == 0.5 and c["beyond_uncertainty"] is False
    c = changed(monkeypatch, {"value": 1.0}, {"value": 1.5})
    assert c["delta"] == 0.5 and c["beyond_uncertainty"] is None
    c = changed(monkeypatch, {"value": "grade 2"}, {"value": "grade 3", "uncertainty": 0.2})
    assert c["delta"] is None and c["beyond_uncertainty"] is None


def test_inline_marks_the_changed_words():
    assert timeline.inline("grade 2 tumor", "grade 3 tumor") == [
        ("same", "grade "), ("removed", "2"), ("added", "3"), ("same", " tumor")]
    assert timeline.sentences("One. Two!") == ["One.", "Two!"]
    assert timeline.similarity("a b", "a b") == 1.0
