"""Comparing two versions: entries, findings with their changed words, alerts raised, cleared and
reworded, workbench summaries, counts and the summary line. Findings, alerts and summaries are
stand-ins keyed by the version, so each case is exact."""

import pytest

from tests.test_timeline import NOW, breast_file, ca153
from tumorkit import compare, overview, timeline
from tumorkit.model import OBSERVED, Alert, Finding, add_version

RULE = "a stand-in rule"


def alert(what, key="", opens=("labs", "e0001")):
    return Alert(what, OBSERVED, RULE, key=key, opens=opens)


def card(headline, n=1):
    return {"key": "labs", "title": "Labs", "status": "implemented", "headline": headline,
            "lines": [], "count": n}


def three():
    """Version 1 empty, 2 with one CA 15-3 value, 3 with a second and the first withdrawn."""
    return add_version(breast_file([28]), [ca153(2, 44)], "next value", withdraw=["e0001"],
                       now=NOW)


def stand_ins(monkeypatch, findings, alerts, cards):
    """Each workbench output as a dict from the version number to what it returns."""
    monkeypatch.setattr(timeline, "all_findings", lambda f: findings.get(len(f.versions), []))
    monkeypatch.setattr(timeline, "all_alerts", lambda f: alerts.get(len(f.versions), []))
    monkeypatch.setattr(overview, "cards", lambda f: cards.get(len(f.versions), []))


@pytest.fixture
def d(monkeypatch):
    stand_ins(monkeypatch, findings={
        2: [Finding("labs:latest", "CA 15-3 is 28 U/mL, within its interval.", OBSERVED),
            Finding("labs:gone", "One value only.", OBSERVED)],
        3: [Finding("labs:latest", "CA 15-3 is 44 U/mL, above its interval.", OBSERVED),
            Finding("labs:rise", "A rise of 16 U/mL.", OBSERVED)]},
        alerts={
        2: [alert("CA 15-3 above 30", key="labs:high"), alert("Check the unit"),
            alert("Old rule fired", key="labs:old")],
        3: [alert("CA 15-3 above 30 U/mL", key="labs:high"), alert("Check the unit, mg/L"),
            alert("New rule fired", key="labs:new")]},
        cards={2: [card("1 value")], 3: [card("2 values", 2)]})
    return compare.compare(three(), 2, 3)


def test_entries_added_and_withdrawn(d):
    assert [e.id for e in d["entries_added"]] == ["e0002"]
    assert [e.id for e in d["entries_withdrawn"]] == ["e0001"]


def test_findings_new_gone_and_changed_with_the_changed_words(d):
    assert [f.key for f in d["findings_added"]] == ["labs:rise"]
    assert [f.key for f in d["findings_removed"]] == ["labs:gone"]
    [c] = d["findings_changed"]
    assert c["after"].key == "labs:latest" and c["whole"] is False
    assert ("removed", "28") in c["inline"] and ("added", "44") in c["inline"]
    assert ("removed", "within") in c["inline"] and ("added", "above") in c["inline"]


def test_an_alert_reworded_is_neither_raised_nor_cleared(d):
    pairs = [(x["before"].what, x["after"].what) for x in d["alerts_changed"]]
    assert pairs == [("CA 15-3 above 30", "CA 15-3 above 30 U/mL"),   # the same key
                     ("Check the unit", "Check the unit, mg/L")]       # no key, same rule
    assert d["alerts_changed"][0]["inline"][-1] == ("added", " U/mL")
    assert [x.key for x in d["alerts_raised"]] == ["labs:new"]       # other keys: other alerts
    assert [x.key for x in d["alerts_cleared"]] == ["labs:old"]


def test_two_unkeyed_alerts_by_one_rule_are_not_guessed_into_a_pair(monkeypatch):
    stand_ins(monkeypatch, findings={}, cards={}, alerts={
        2: [alert("A")], 3: [alert("B"), alert("C")]})
    d = compare.compare(three(), 2, 3)
    assert d["alerts_changed"] == [] and len(d["alerts_raised"]) == 2
    assert [x.what for x in d["alerts_cleared"]] == ["A"]


def test_the_workbench_summaries_that_changed(d):
    [c] = d["cards_changed"]
    assert (c["key"], c["before"], c["after"]) == ("labs", "1 value", "2 values")
    assert (c["count_before"], c["count_after"]) == (1, 2)


def test_counts_and_the_summary_line(d):
    assert d["counts"] == {"entries_added": 1, "entries_withdrawn": 1, "findings_added": 1,
                           "findings_changed": 1, "findings_removed": 1, "alerts_raised": 1,
                           "alerts_changed": 2, "alerts_cleared": 1, "cards_changed": 1,
                           "profile_changed": 0}
    assert compare.summary_line(d) == (
        "Version 2 to 3: 1 entry added, 1 entry withdrawn, 1 finding new, 1 finding changed, "
        "1 finding gone, 1 alert raised, 2 alerts changed, 1 alert cleared, 1 workbench "
        "summary changed.")
    assert d["snapshot"] == compare.SNAPSHOT and d["problem"] is None


def test_an_alert_whose_consequence_evidence_or_trust_changed_under_the_same_words(monkeypatch):
    from tumorkit.model import INFERENCE

    same = alert("CA 15-3 above 30", key="labs:high")
    stand_ins(monkeypatch, findings={}, cards={}, alerts={
        2: [same],
        3: [Alert("CA 15-3 above 30", INFERENCE, RULE, key="labs:high", consequence=3,
                  trust="moderate", opens=same.opens)]})
    d = compare.compare(three(), 2, 3)
    [x] = d["alerts_changed"]
    assert x["changed"] == ["consequence", "evidence", "trust"]
    assert d["alerts_raised"] == [] and d["alerts_cleared"] == [] and d["counts"][
        "alerts_changed"] == 1


def test_an_alert_without_a_key_whose_consequence_changed_under_the_same_words(monkeypatch):
    from tumorkit.model import INFERENCE

    old = alert("Check the unit")                     # no key: its id is words, rule, opens
    stand_ins(monkeypatch, findings={}, cards={}, alerts={
        2: [old], 3: [Alert(old.what, INFERENCE, RULE, consequence=3, trust="weak",
                            opens=old.opens)]})
    d = compare.compare(three(), 2, 3)
    [x] = d["alerts_changed"]
    assert x["changed"] == ["consequence", "evidence", "trust"] and not x["after"].key
    assert d["alerts_raised"] == [] and d["alerts_cleared"] == []
    assert "1 alert changed" in compare.summary_line(d)


def test_an_unchanged_alert_without_a_key_is_not_listed(monkeypatch):
    stand_ins(monkeypatch, findings={}, cards={}, alerts={
        2: [alert("Check the unit")], 3: [alert("Check the unit")]})
    assert compare.compare(three(), 2, 3)["counts"]["alerts_changed"] == 0


def test_a_finding_whose_only_change_is_its_evidence_label(monkeypatch):
    from tumorkit.model import INFERENCE

    stand_ins(monkeypatch, alerts={}, cards={}, findings={
        2: [Finding("k", "Grade 2.", OBSERVED)], 3: [Finding("k", "Grade 2.", INFERENCE)]})
    [c] = compare.compare(three(), 2, 3)["findings_changed"]
    assert c["changed"] == ["evidence"] and c["whole"] is False


@pytest.mark.parametrize("a, b", [(0, 2), (2, 9), ("2", 3), (True, 2), (None, None)])
def test_a_version_the_file_does_not_have_gives_an_empty_comparison(a, b):
    d = compare.compare(three(), a, b)
    assert "this file has versions 1 to 3" in d["problem"]
    assert set(d["counts"].values()) == {0} and d["entries_added"] == []
    assert compare.summary_line(d).startswith("No comparison: this file has versions 1 to 3")


def test_either_order_is_older_first(monkeypatch, d):
    assert (d["a"], d["b"]) == (2, 3)
    back = compare.compare(three(), 3, 2)
    assert back == d


def test_a_version_with_itself_changes_nothing(monkeypatch):
    d = compare.compare(three(), 3, 3)
    assert set(d["counts"].values()) == {0}
    assert compare.summary_line(d) == "Version 3 to 3: no change."


def test_texts_that_share_little_are_shown_whole(monkeypatch):
    stand_ins(monkeypatch, alerts={}, cards={}, findings={
        2: [Finding("k", "Grade 2 of 3.", OBSERVED)],
        3: [Finding("k", "No tumour seen in the margins today.", OBSERVED)]})
    [c] = compare.compare(three(), 2, 3)["findings_changed"]
    assert c["whole"] is True


def test_the_delta_line_of_each_version(d):
    f = three()
    assert compare.delta_line(f, 1) == "The first version: nothing earlier to compare it with."
    assert compare.delta_line(f, 3).startswith("Since version 2: 1 entry added")
    for bad in (0, 4, "3", True, None):
        assert compare.delta_line(f, bad) == ""


def test_on_real_workbenches():
    g = add_version(breast_file([28]), [ca153(2, 44)], "next value", now=NOW)
    d = compare.compare(g, 2, 3)
    assert [c["after"].key for c in d["findings_changed"]] == ["labs:CA 15-3:latest"]
    assert d["findings_changed"][0]["inline"] and d["cards_changed"]
    assert compare.summary_line(d).startswith("Version 2 to 3: 1 entry added")
