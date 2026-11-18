"""Treatment: courses, lines of therapy (stated or reconstructed), durations and the swimmer data,
on hand-written synthetic files."""

from dataclasses import replace
from datetime import date, timedelta

import pytest

from tumorkit import workbench
from tumorkit.model import (
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    Entry,
    Finding,
    add_version,
    new_file,
)
from tumorkit.workbench import Workbench, treatment

NO_STOP = "no stop date recorded"

NOW = "2026-01-01T00:00:00+00:00"
DAY0 = date(2025, 1, 1)


def day(n: int) -> str:
    return (DAY0 + timedelta(days=n)).isoformat()


def tx(name, start, end=None, **details):
    """A treatment course starting on day ``start`` (None: no start date)."""
    return Entry(kind="treatment", name=name, date=None if start is None else day(start),
                 end_date=None if end is None else day(end), details=details)


def event(n, name, **details):
    return Entry(kind="event", name=name, date=day(n), details=details)


def make(*entries, cancer="breast", dates="calendar"):
    f = new_file("SYN-T-001", "Synthetic treatment test", cancer, kind="synthetic", dates=dates,
                 now=NOW)
    return add_version(f, list(entries), "courses", now=NOW)


def numbers(file):
    return [(x["number"], x["drugs"]) for x in treatment.lines(file)]


def test_a_course_from_each_entry():
    f = make(tx("Carboplatin + Paclitaxel/ Pembrolizumab, ", 0, 90, intent="palliative", line=1,
                stopped_for="progression"),
             tx("Regimen X", 100, drugs=[" Letrozole ", "PALBOCICLIB", "letrozole"]))
    a, b = treatment.courses(f)
    assert a == {"id": "e0001", "name": "Carboplatin + Paclitaxel/ Pembrolizumab, ",
                 "drugs": ["carboplatin", "paclitaxel", "pembrolizumab"],
                 "drugs_from": "recognised in the name", "alongside": [], "unread": [],
                 "start": day(0), "end": day(90), "intent": "palliative", "line": 1,
                 "stopped_for": "progression"}
    assert b["drugs"] == ["letrozole", "palbociclib"] and b["drugs_from"] == "stated"
    assert b["end"] == NO_STOP
    assert b["line"] is None and b["stopped_for"] is None and b["intent"] == ""


def test_stated_lines_are_kept_as_they_are():
    # the default rule would put both in one line (5 days apart); the record says otherwise
    f = make(tx("A", 0, 30, line=1), tx("B", 5, 60, line=2), tx("A", 400, line=1))
    ls = treatment.lines(f)
    assert [(x["number"], x["how"], x["evidence"]) for x in ls] == [
        (1, "stated in the record", OBSERVED), (2, "stated in the record", OBSERVED)]
    assert [c["id"] for c in ls[0]["courses"]] == ["e0001", "e0003"]
    assert ls[0]["end"] == NO_STOP and ls[0]["note"] == ""


def test_a_drug_added_inside_the_window_stays_in_the_line():
    f = make(tx("A", 0, 100), tx("B", 10, 100))
    [x] = treatment.lines(f)
    assert x["number"] == 1 and x["drugs"] == ["a", "b"] and x["evidence"] == INFERENCE
    assert x["how"] == "reconstructed by default rule (placeholder)"
    assert x["end"] == day(100)


def test_a_switch_after_the_window_starts_a_new_line():
    f = make(tx("A", 0, 50), tx("B", 10, 50), tx("C", 60))
    assert numbers(f) == [(1, ["a", "b"]), (2, ["c"])]
    second = treatment.lines(f)[1]
    assert "c started 60 days after the line's start, beyond the 28-day window" in \
        second["reasons"][0]


def test_a_gap_longer_than_the_rule_starts_a_new_line():
    rule = treatment.DEFAULT
    assert rule.gap_days == 120 and rule.source.kind == PLACEHOLDER
    assert "placeholder" in rule.source.cite or "not validated" in rule.source.cite
    same = make(tx("A", 0, 30), tx("A", 30 + rule.gap_days))
    assert numbers(same) == [(1, ["a"])]                  # a gap of exactly 120 days
    new = make(tx("A", 0, 30), tx("A", 31 + rule.gap_days))
    assert numbers(new) == [(1, ["a"]), (2, ["a"])]
    assert "121 days without treatment" in treatment.lines(new)[1]["reasons"][0]


def test_overlapping_courses():
    # the same drug again while the line runs stays in it; a new drug overlapping it after the
    # window starts a new line
    f = make(tx("A", 0, 100), tx("A", 50, 120), tx("B", 60, 90))
    assert numbers(f) == [(1, ["a"]), (2, ["b"])]
    assert [c["id"] for c in treatment.lines(f)[0]["courses"]] == ["e0001", "e0002"]
    # dropping a drug (maintenance) is not a new line
    assert numbers(make(tx("A + B", 0, 90), tx("A", 95))) == [(1, ["a", "b"])]


def test_the_nsclc_rule_is_applied_only_to_nsclc():
    rule = treatment.rule_for("Non-Small-Cell Lung Cancer")
    assert rule.source.kind == LITERATURE and "doi:10.2196/29017" in rule.source.cite
    assert (rule.window_days, rule.gap_days) == (28, 180)
    for other in ("breast", "lung", "small cell lung cancer", ""):
        assert treatment.rule_for(other) is treatment.DEFAULT
    # the research note's example: A on day 0, B day 10 = one line; C day 60 = line 2; A again
    # after a 200-day gap = a new line with a gap of 180
    cases = (tx("A", 0, 20), tx("B", 10, 20), tx("C", 60, 70), tx("A", 270))
    assert numbers(make(*cases, cancer="nsclc")) == [(1, ["a", "b"]), (2, ["c"]), (3, ["a"])]
    # a gap of 150 days: the NSCLC rule keeps one line, the default (breast) starts a new one
    gap = (tx("A", 0, 30), tx("A", 180))
    assert numbers(make(*gap, cancer="non-small cell lung cancer")) == [(1, ["a"])]
    assert numbers(make(*gap, cancer="breast")) == [(1, ["a"]), (2, ["a"])]
    x = treatment.lines(make(*gap, cancer="nsclc"))[0]
    assert x["how"] == "reconstructed by Meng 2021, metastatic NSCLC"
    # every line the published rule decided names what of the paper is not applied
    not_applied = "drug substitutions, maintenance drugs and gap exceptions"
    assert not_applied in x["uncertainty_note"] and not_applied in x["reasons"][-1]
    assert not_applied in treatment.findings(make(*gap, cancer="nsclc"))[0].detail[
        "uncertainty_note"]
    assert treatment.DEFAULT.not_applied == ""
    assert not any("not applied" in r for r in treatment.lines(make(*gap))[0]["reasons"])


def test_mixed_stated_and_unstated():
    f = make(tx("A", 0, 100, line=1), tx("B", 10, 100), tx("C", 200))
    one, two = treatment.lines(f)
    assert one["number"] == 1 and one["drugs"] == ["a", "b"] and one["evidence"] == INFERENCE
    assert one["how"] == "stated in the record; e0002 placed in it by default rule (placeholder)"
    assert two["number"] == 2 and two["how"].startswith("reconstructed by")
    assert "the stated lines were kept" in one["note"]
    assert one["note"] == two["note"] and "placed by default rule" in one["note"]
    # a reconstructed line where the record already numbers the next line stays unnumbered
    g = make(tx("A", 0, 30, line=1), tx("B", 100, 130), tx("C", 300, line=2))
    ls = treatment.lines(g)
    assert [x["number"] for x in ls] == [1, None, 2]
    assert ls[1]["label"] == "Unnumbered line (e0002)"
    assert "the record states line 2" in ls[1]["reasons"][-1]
    keys = [x.key for x in treatment.findings(g)]
    assert "treatment:line:unnumbered:e0002" in keys and len(keys) == len(set(keys))
    # a reconstructed line before a stated line 3 takes the free number 1
    h = make(tx("B", 0, 30), tx("C", 300, line=3))
    assert [x["number"] for x in treatment.lines(h)] == [1, 3]


def test_durations_ended_ongoing_and_open():
    f = make(tx("A", 0, 90), tx("B", 100, 200), tx("C", 300), event(400, "Seen in clinic"))
    one, two, three = treatment.durations(f)
    assert (one["days_on_treatment"], one["days_to_next"], one["next"]) == (90, 100, "Line 2")
    assert (two["days_on_treatment"], two["days_to_next"]) == (100, 200)
    assert three["ongoing"] and three["days_on_treatment"] == 100   # to the last dated entry
    assert three["days_to_next"] is None and three["next"] == "open"
    assert three["reasons"] == [
        f"100 days to {day(400)}, the file's last dated entry; no stop date is recorded, so the "
        "true time on treatment may be shorter or longer"]


def test_no_stop_date_is_not_shown_as_ongoing():
    f = make(tx("A", 0), tx("B", 200))
    one, two = treatment.lines(f)
    assert one["end"] == NO_STOP and two["end"] == NO_STOP
    row = treatment.durations(f)[0]
    assert row["ongoing"] and row["days_on_treatment"] == 200
    assert row["reasons"][-1] == (f"Line 2 began on {day(200)}; this line's stop is not "
                                  "recorded")
    found = treatment.findings(f)
    assert found[0].text.endswith(f"from {day(0)}, no stop date recorded.")
    assert found[0].detail["stop_recorded"] is False and found[-1].detail["stop_recorded"] is False
    assert treatment.findings(make(tx("A", 0, 30)))[0].detail["stop_recorded"] is True
    assert found[-1].text.startswith("Latest line with no stop date recorded: Line 2")
    assert treatment.summary(f)["headline"] == ("2 lines of therapy, Line 2 with no stop date "
                                                "recorded")
    said = " ".join(x.text for x in found) + " ".join(treatment.summary(f)["lines"])
    assert "ongoing" not in said


def test_drug_names_from_the_kit_list_before_a_split():
    f = make(tx("Carboplatin AUC5 / Paclitaxel 175 mg/m2", 0, 90), tx("Letrozole", 120, 200),
             tx("Letrozole 2.5 mg", 210), tx("trastuzumab/hyaluronidase", 400),
             tx("Carboplatin and paclitaxel", 700))
    cs = treatment.courses(f)
    assert [c["drugs"] for c in cs] == [["carboplatin", "paclitaxel"], ["letrozole"],
                                        ["letrozole"], ["trastuzumab"],
                                        ["carboplatin", "paclitaxel"]]
    assert {c["drugs_from"] for c in cs} == {"recognised in the name"}
    # a dose in the name is not a new drug: letrozole 2.5 mg stays in letrozole's line
    assert numbers(f) == [(1, ["carboplatin", "paclitaxel"]), (2, ["letrozole"]),
                          (3, ["trastuzumab"]), (4, ["carboplatin", "paclitaxel"])]


def test_a_drug_the_list_does_not_hold_is_kept_beside_one_it_does():
    # Drugx stands for a drug the kit's list does not hold
    f = make(tx("Carboplatin + Drugx", 0, 80), tx("Drugx", 85), cancer="nsclc")
    a, b = treatment.courses(f)
    assert a["drugs"] == ["carboplatin", "drugx"]
    assert a["drugs_from"] == "partly recognised in the name"
    assert b["drugs_from"] == "split from the name"
    [line] = treatment.lines(f)                        # drugx goes on alone: one line
    assert line["drugs"] == ["carboplatin", "drugx"]
    g = make(tx("Docetaxel", 0), tx("Docetaxel + Drugx", 20), cancer="nsclc")
    [line] = treatment.lines(g)
    assert line["drugs"] == ["docetaxel", "drugx"]
    assert any(r.startswith("e0002 belongs to it") and "set details.drugs to state them" in r
               for r in line["reasons"])
    h = make(tx("Docetaxel", 0, 30), tx("Drugx", 200), cancer="nsclc")
    assert "set details.drugs to state them" in treatment.lines(h)[1]["reasons"][0]
    # drugs the list holds need no such note: pemetrexed maintenance stays in its line
    k = make(tx("Carboplatin + Pemetrexed", 0, 80), tx("Pemetrexed maintenance", 85),
             cancer="nsclc")
    [line] = treatment.lines(k)
    assert line["drugs"] == ["carboplatin", "pemetrexed"]
    assert not any("details.drugs" in r for r in line["reasons"])


def test_an_abbreviation_or_a_brand_name_reads_as_its_generic_name():
    f = make(tx("Docetaxel", 0, 60), tx("5-FU 400 mg/m2", 100))
    assert numbers(f) == [(1, ["docetaxel"]), (2, ["fluorouracil"])]
    [c] = treatment.courses(make(tx("5-FU + Docetaxel", 0)))
    assert (c["drugs"], c["drugs_from"]) == (["fluorouracil", "docetaxel"],
                                             "recognised in the name")
    # the abbreviation, the brand name and the generic name are one drug: no new line
    assert len(treatment.lines(make(tx("5-FU", 0, 60), tx("Fluorouracil", 100)))) == 1
    assert len(treatment.lines(make(tx("Herceptin + Perjeta", 0, 60),
                                    tx("Trastuzumab + Pertuzumab", 100)))) == 1


def test_a_stated_drug_and_the_same_drug_read_from_a_name_are_one_drug():
    # details.drugs goes through the same reader, so a stated brand name or abbreviation matches
    f = make(tx("Course 1", 0, 60, drugs=["Herceptin"]), tx("Herceptin", 100))
    [line] = treatment.lines(f)
    assert line["drugs"] == ["trastuzumab"]
    assert treatment.courses(f)[0]["drugs_from"] == "stated"
    g = make(tx("Course 1", 0, 60, drugs=["5-FU", "Drugx"]), tx("Fluorouracil", 100))
    assert treatment.lines(g)[0]["drugs"] == ["fluorouracil", "drugx"]  # an unknown name is kept
    assert len(treatment.lines(g)) == 1


def test_a_premedication_is_not_a_lines_drug():
    f = make(tx("Docetaxel", 0, 60), tx("Docetaxel with dexamethasone premedication", 100))
    [line] = treatment.lines(f)
    assert line["drugs"] == ["docetaxel"]
    # named on its own, a drug given alongside is a course with no anticancer drug: it is
    # placed by its dates, and its reason says so
    g = make(tx("Docetaxel", 0, 60), tx("Dexamethasone", 10))
    [line] = treatment.lines(g)
    assert line["drugs"] == ["docetaxel"]
    assert any("no anticancer drug name could be read" in r for r in line["reasons"])
    # stated in details.drugs it is not a line's drug either: stating the d of VRd starts no line
    h = make(tx("VRd", 0, 60),
             tx("Course 2", 100, drugs=["Bortezomib", "Lenalidomide", "Dexamethasone"]))
    [line] = treatment.lines(h)
    assert line["drugs"] == ["bortezomib", "lenalidomide"]
    assert treatment.courses(h)[1]["drugs_from"] == "stated"
    # and a course that states only such a drug is read from its name, like an unstated one
    [c] = treatment.courses(make(tx("Docetaxel", 0, drugs=["Dexamethasone"])))
    assert (c["drugs"], c["drugs_from"]) == (["docetaxel"], "recognised in the name")
    assert c["alongside"] == ["dexamethasone"]


@pytest.mark.parametrize("bone", ["Denosumab", "Zoledronic acid 4 mg IV", "Xgeva"])
def test_a_drug_given_alongside_never_starts_a_line(bone):
    # the commonest course in metastatic breast cancer: a bone agent beside the endocrine line
    after = make(tx("Letrozole + palbociclib", 0), tx(bone, 100))
    [line] = treatment.lines(after)
    assert line["drugs"] == ["letrozole", "palbociclib"] and len(line["courses"]) == 2
    assert "is counted as given alongside), so it was placed by its dates alone" in \
        " ".join(line["reasons"])
    # recorded first, it has no line to join: it starts none and is listed outside the lines
    before = make(tx(bone, 0), tx("Letrozole + palbociclib", 100))
    [line] = treatment.lines(before)
    assert (line["number"], line["drugs"]) == (1, ["letrozole", "palbociclib"])
    assert [c["id"] for c in line["courses"]] == ["e0002"]
    assert "e0002 starts it: no line began before it" in line["reasons"][0]
    one, outside = treatment.durations(before)
    assert (outside["line"], outside["course_ids"], outside["start"]) == (None, ["e0001"], day(0))
    assert outside["days_on_treatment"] is None
    assert "counted as given alongside, and no line was running at its start, so it starts no " \
        "line" in outside["reasons"][0]
    assert "1 course of drugs given alongside not placed in a line." in \
        treatment.summary(before)["lines"]
    assert [b["label"] for b in treatment.swimmer(before)["bars"]] == ["Line 1"]
    assert [f.key for f in treatment.findings(before)] == ["treatment:line:1",
                                                           "treatment:current"]
    # long after a line ended it joins nothing either, and the next course is still line 2
    late = make(tx("Docetaxel", 0, 60), tx(bone, 400), tx("Capecitabine", 420))
    assert numbers(late) == [(1, ["docetaxel"]), (2, ["capecitabine"])]
    # a course whose drugs the reader cannot tell (Chemotherapy) is still a line of its own
    assert len(treatment.lines(make(tx("Docetaxel", 0, 60), tx("Chemotherapy", 250)))) == 2
    # a file that holds nothing else has no line, and says so
    alone = make(tx(bone, 0))
    assert treatment.lines(alone) == [] and treatment.findings(alone) == []
    assert treatment.summary(alone)["headline"] == "No line of therapy: 1 course in no line"


def test_a_course_given_alongside_adds_no_dates_to_its_line():
    # the usual record: a bone agent with no stop date beside endocrine lines that change
    f = make(tx("Letrozole", 0, 100), tx("Denosumab", 50))
    [line] = treatment.lines(f)
    assert line["end"] == day(100) and len(line["courses"]) == 2
    assert "Every line has a stop date; the latest to end is Line 1" in \
        treatment.findings(f)[-1].text
    assert treatment.swimmer(f)["bars"][0]["end"] == day(100)
    assert treatment.durations(f)[0]["days_on_treatment"] == 100
    # so the same drug given again long after is a new line, as it is without the bone agent
    again = make(tx("Letrozole", 0, 100), tx("Denosumab", 50), tx("Letrozole", 800))
    assert [x["number"] for x in treatment.lines(again)] == [1, 2]
    [line] = treatment.lines(make(tx("Letrozole", 0, 100), tx("Zoledronic acid", 200, 900)))
    assert line["end"] == day(100)
    # a line the record states for such a course keeps the course's own dates and names it
    only = make(tx("Denosumab", 0, 30, line=2))
    [line] = treatment.lines(only)
    assert (line["number"], line["end"]) == (2, day(30))
    assert "no drug named (denosumab: counted as given alongside)" in \
        treatment.findings(only)[0].text
    # a stated line takes its dates from its anticancer courses, as a reconstructed one does
    stated = make(tx("Denosumab", -60, line=1), tx("Letrozole", 0, 100, line=1))
    [line] = treatment.lines(stated)
    assert (line["start"], line["end"]) == (day(0), day(100))
    assert treatment.durations(stated)[0]["days_on_treatment"] == 100
    # and has no dates when its only anticancer course has none: the bone agent's are not lent
    undated = make(tx("Denosumab", 0, 500, line=1), tx("Letrozole", None, line=1))
    [line] = treatment.lines(undated)
    assert line["start"] is None and treatment.swimmer(undated)["bars"] == []


def test_stated_drugs_given_alongside_never_make_the_course_name_a_drug():
    f = make(tx("Letrozole", 0), tx("Course 2", 100, drugs=["Dexamethasone"]),
             tx("Supportive care", 150, drugs=["Denosumab"]),
             tx("Injector", 200, drugs=["pegfilgrastim on-body injector"]))
    [line] = treatment.lines(f)
    assert line["drugs"] == ["letrozole"]
    assert [(c["drugs"], c["drugs_from"]) for c in treatment.courses(f)[1:]] == \
        [([], "no drug name read")] * 3
    # the name's other words are said in the reason, neither kept as a drug nor dropped silently
    g = make(tx("Letrozole + Drugx", 0, drugs=["Dexamethasone"]))
    [c] = treatment.courses(g)
    assert (c["drugs"], c["drugs_from"], c["unread"]) == (
        ["letrozole"], "partly recognised in the name", ["drugx"])
    assert "drugx in the course name was not read as a drug" in \
        " ".join(treatment.lines(g)[0]["reasons"])
    # and they are said wherever the course is shown: in a stated line, and in no line at all
    stated = make(tx("Drugx", 0, drugs=["Dexamethasone"], line=1))
    [line] = treatment.lines(stated)
    assert "e0001: drugx in the course name was not read as a drug" in line["reasons"][0]
    assert ("no drug named (dexamethasone: counted as given alongside; drugx: in a course name, "
            "not read as a drug)") in treatment.findings(stated)[0].text
    alone = make(tx("Drugx", 0, drugs=["Pegfilgrastim"]))
    [row] = treatment.durations(alone)
    assert "names only pegfilgrastim" in row["reasons"][0]
    assert "drugx in the course name was not read as a drug" in row["reasons"][0]


def test_a_course_with_no_drug_name_is_never_placed_silently():
    f = make(tx("Docetaxel", 0, 60), tx("100 mg", 10))
    [line] = treatment.lines(f)
    assert treatment.courses(f)[1]["drugs_from"] == "no drug name read"
    assert any(r.startswith("e0002 belongs to it") and "no anticancer drug name could be read "
               "from the course name, so it was placed by its dates alone" in r
               for r in line["reasons"])


R, P, S = "recognised in the name", "partly recognised in the name", "split from the name"


@pytest.mark.parametrize("name, drugs, how", [
    ("Paclitaxel 80 mg/m2 weekly", ["paclitaxel"], R),
    ("Paclitaxel 80 mg/m\u00b2", ["paclitaxel"], R),
    ("Docetaxel 75 mg/m2 every 3 weeks", ["docetaxel"], R),
    ("Carboplatin (AUC 5) + Pemetrexed (500 mg/m2)", ["carboplatin", "pemetrexed"], R),
    ("Carboplatin AUC5 / Paclitaxel 175 mg/m2", ["carboplatin", "paclitaxel"], R),
    ("Cycle 3 Pemetrexed", ["pemetrexed"], R),
    ("Pemetrexed C3D1", ["pemetrexed"], R),
    ("Pemetrexed (Alimta)", ["pemetrexed"], R),
    ("3-weekly pemetrexed", ["pemetrexed"], R),
    ("Docetaxel Ramucirumab", ["docetaxel", "ramucirumab"], R),
    # a regimen acronym reads as its drugs, an abbreviation or a brand name as its generic name
    # a drug given alongside (prednisone, leucovorin) is not a line's drug, in an acronym either
    ("R-CHOP x6", ["rituximab", "cyclophosphamide", "doxorubicin", "vincristine"], R),
    ("FOLFOX", ["fluorouracil", "oxaliplatin"], R),
    ("5-FU", ["fluorouracil"], R),
    ("5FU", ["fluorouracil"], R),
    ("T-DM1", ["trastuzumab emtansine"], R),
    ("Abraxane", ["nab-paclitaxel"], R),
    ("Herceptin + Perjeta", ["trastuzumab", "pertuzumab"], R),
    ("Trastuzumab-dkst", ["trastuzumab"], R),
    ("ado-trastuzumab emtansine", ["trastuzumab emtansine"], R),
    ("Olaparib tablets", ["olaparib"], R),
    ("Docetaxel with dexamethasone premedication", ["docetaxel"], R),
    # a name the list does not hold is kept, and the reading says so (Drugx, Drugy: made up)
    ("Carboplatin + Drugx", ["carboplatin", "drugx"], P),
    ("Drugx", ["drugx"], S),
    ("Docetaxel Drugx", ["docetaxel", "drugx"], P),
    ("Drugx followed by Drugy", ["drugx", "drugy"], S),
    ("Drugx Drugy", ["drugx drugy"], S),  # the documented limit: no separator, one name
    ("AC then T", ["doxorubicin", "cyclophosphamide", "t"], P),  # T alone is not read
    ("Anastrozole with ovarian suppression", ["anastrozole", "ovarian suppression"], P),
    ("Paclitaxel weekly x12", ["paclitaxel"], R),
    ("Docetaxel cycle 3", ["docetaxel"], R),
    ("Trastuzumab (Herceptin)", ["trastuzumab"], R),
    ("Pemetrexed q3w D1", ["pemetrexed"], R),
    ("10-mg", [], "no drug name read"),
    ("Radiotherapy", [], "no drug name read"),
    ("Chemotherapy", [], "no drug name read"),
    # round 4: routes, schedules in words, joiners, diluents, arms, hyphens and quotes
    ("Capecitabine 1000 mg/m2 twice daily", ["capecitabine"], R),
    ("Gemcitabine 1000 mg/m2 on days 1 and 8", ["gemcitabine"], R),
    ("Capecitabine BID d1-14", ["capecitabine"], R),
    ("Trastuzumab IV", ["trastuzumab"], R),
    ("Trastuzumab SC", ["trastuzumab"], R),
    ("Oral vinorelbine", ["vinorelbine"], R),
    ("Docetaxel x 6", ["docetaxel"], R),
    ("Docetaxel q 3 weeks", ["docetaxel"], R),
    ("Docetaxel plus Carboplatin", ["docetaxel", "carboplatin"], R),
    ("Docetaxel with Carboplatin", ["docetaxel", "carboplatin"], R),
    ("Docetaxel then Carboplatin", ["docetaxel", "carboplatin"], R),
    ("Docetaxel followed by Carboplatin", ["docetaxel", "carboplatin"], R),
    ("Docetaxel; Pemetrexed", ["docetaxel", "pemetrexed"], R),
    ("Arm A: Docetaxel", ["docetaxel"], R),
    ("Docetaxel + saline", ["docetaxel"], R),
    ("Paclitaxel in 250 ml saline", ["paclitaxel"], R),
    ("Carboplatin-Paclitaxel", ["carboplatin", "paclitaxel"], R),
    ("Trastuzumab-hyaluronidase", ["trastuzumab"], R),
    ("Trastuzumab and hyaluronidase-oysk", ["trastuzumab"], R),
    ("Drugx-Paclitaxel", ["paclitaxel", "drugx"], P),
    ("nab-paclitaxel", ["nab-paclitaxel"], R),
    ('"Pemetrexed"', ["pemetrexed"], R),
    ("Pemetrexed (Alimta", ["pemetrexed"], R),  # an unclosed bracket around a brand name
])
def test_how_a_course_name_is_read(name, drugs, how):
    [c] = treatment.courses(make(tx(name, 0)))
    assert (c["drugs"], c["drugs_from"]) == (drugs, how)


@pytest.mark.parametrize("first, second, cancer", [
    ("Paclitaxel 80 mg/m2 weekly", "Paclitaxel 175 mg/m2 q3w", "breast"),
    ("Carboplatin + Pemetrexed", "Pemetrexed maintenance", "nsclc"),
    ("Pemetrexed q3w", "Pemetrexed", "nsclc"),
    ("Nivolumab every 2 weeks", "Nivolumab", "nsclc"),
    ("Capecitabine", "Capecitabine 1000 mg/m2 twice daily", "breast"),
    ("Trastuzumab IV", "Trastuzumab SC", "breast"),
    ("Docetaxel", "Docetaxel x 6", "breast"),
    ("Arm A: Docetaxel", "Arm B: Docetaxel", "breast"),
    ("Carboplatin + Paclitaxel", "Carboplatin-Paclitaxel", "breast"),
    ("Trastuzumab", "Trastuzumab and hyaluronidase-oysk", "breast"),
    ("Docetaxel", "Docetaxel + saline", "breast"),
    ("Pemetrexed", '"Pemetrexed"', "nsclc"),
    ("FOLFOX", "FOLFOX-6", "colorectal"),
    ("Trastuzumab", "Trastuzumab-dkst", "breast"),
    ("Abraxane", "nab-paclitaxel", "breast"),
    # a regimen written out and then by its acronym (or the other way round) is one line
    ("Oxaliplatin + 5-FU + leucovorin", "FOLFOX", "colorectal"),
    ("FOLFOX", "Oxaliplatin + 5-FU + leucovorin", "colorectal"),
    ("Bortezomib + lenalidomide + dexamethasone", "VRd", "myeloma"),
    ("Rituximab + cyclophosphamide + doxorubicin + vincristine + prednisone", "R-CHOP",
     "lymphoma"),
])
def test_a_dose_or_schedule_change_is_not_a_new_line(first, second, cancer):
    f = make(tx(first, 0, 84), tx(second, 100), cancer=cancer)
    assert len(treatment.lines(f)) == 1


def test_a_course_that_names_no_drug_is_placed_by_its_dates_and_says_so():
    f = make(tx("Docetaxel", 0, 60), tx("Radiotherapy", 70, 80), tx("Chemotherapy", 250))
    one, two = treatment.lines(f)
    assert one["drugs"] == ["docetaxel"] and two["drugs"] == []
    said = ("no anticancer drug name could be read from the course name, so it was placed by its "
            "dates alone")
    assert any(r.startswith("e0002 belongs to it") and said in r for r in one["reasons"])
    assert two["reasons"][0].startswith("e0003 starts it") and said in two["reasons"][0]
    shown = " ".join(x.text for x in treatment.findings(f))
    assert "radiotherapy" not in shown.lower() and "chemotherapy" not in shown.lower()


def test_the_note_also_names_courses_already_in_the_compared_line():
    f = make(tx("Drugx + Pertuzumab", 0, 60), tx("Trastuzumab + Pertuzumab", 100))
    two = treatment.lines(f)[1]
    assert "drug names of e0001 were read from the course name" in two["reasons"][0]
    assert "set details.drugs to state them" in two["reasons"][0]


def test_reading_a_long_name_is_fast():
    import time
    name = ("Paclitaxel 80 mg/m2 weekly + " * 7000)[:200_000]
    t = time.perf_counter()
    treatment.courses(make(tx(name, 0)))
    assert time.perf_counter() - t < 5


def test_a_name_the_list_does_not_know_is_split_and_cleaned():
    [c] = treatment.courses(make(tx("Drugx 2.5 mg and Drugy / m2, 5 units + AUC", 0)))
    assert c["drugs"] == ["drugx", "drugy"] and c["drugs_from"] == "split from the name"
    f = make(tx("Studydrug", 0, 30), tx("Otherdrug", 60))
    assert "set details.drugs to state them" in treatment.lines(f)[1]["reasons"][0]
    stated = make(tx("Studydrug", 0, 30, drugs=["studydrug"]), tx("X", 60, drugs=["otherdrug"]))
    assert "details.drugs" not in treatment.lines(stated)[1]["reasons"][0]


def test_finding_texts_cut_each_drug_name_to_40_characters():
    long = "z" * 60
    text = treatment.findings(make(tx("X", 0, 30, drugs=[long, "b"])))[0].text
    assert "z" * 40 + ", b" in text and "z" * 41 not in text


def test_a_course_without_a_start_date_is_listed_and_left_out():
    f = make(tx("A", 0, 30, line=1), tx("A", None, line=1), tx("Mystery", None))
    rows = treatment.durations(f)
    assert rows[0]["days_on_treatment"] == 30 and rows[0]["course_ids"] == ["e0001", "e0002"]
    assert "e0002 has no start date and is left out of the arithmetic" in rows[0]["reasons"]
    assert rows[1]["line"] is None and rows[1]["course_ids"] == ["e0003"]
    assert rows[1]["days_on_treatment"] is None and "not placed in a line" in rows[1]["reasons"][0]
    assert "1 course without a start date not placed in a line." in \
        treatment.summary(f)["lines"]
    only = make(tx("A", None, line=2))
    [row] = treatment.durations(only)
    assert row["days_on_treatment"] is None
    assert "no course in this line has a start date" in row["reasons"]
    assert treatment.swimmer(only)["bars"] == []


def test_swimmer_without_marks():
    data = treatment.swimmer(make(tx("A", 0, 90, stopped_for="toxicity"), tx("B", 100)))
    assert data["marks"] == []
    a, b = data["bars"]
    assert (a["label"], a["start"], a["end"], a["ongoing"]) == ("Line 1", day(0), day(90), False)
    assert a["stopped_for"] == ["toxicity"] and a["entry_ids"] == ["e0001"]
    assert b["ongoing"] and b["end"] == day(100) and b["start_day"] is None  # calendar file


def test_swimmer_with_events_and_a_marker_alert():
    def ca153(n, v):
        return Entry(kind="lab", name="CA 15-3", date=day(n), result=f"{v} U/mL",
                     details={"analyte": "CA 15-3", "value": v, "unit": "U/mL", "low": None,
                              "high": 30.0, "ref_source": "the lab report", "ref_cite": "",
                              "known": True, "reported": f"{v} U/mL"})
    f = make(tx("A", 0, 200), tx("B", 250), event(180, "Scan shows growth", type="progression"),
             event(190, "Phone call"), ca153(100, 28), ca153(150, 44), event(-30, "Biopsy",
                                                                             type="diagnosis"))
    marks = treatment.swimmer(f)["marks"]
    assert [(m["kind"], m["date"], m["on_line"]) for m in marks] == [
        ("event", day(-30), ""), ("marker", day(150), "Line 1"), ("event", day(180), "Line 1")]
    assert marks[0]["label"] == "diagnosis: Biopsy" and marks[1]["entry_ids"] == ["e0006"]
    assert "CA 15-3 rose" in marks[1]["label"]
    # the same file with a cancer the marker rule does not cover: no marker mark
    other = make(tx("A", 0, 200), ca153(100, 28), ca153(150, 44), cancer="colorectal")
    assert treatment.swimmer(other)["marks"] == []


@pytest.fixture
def response_registered(monkeypatch):
    """A response workbench in the registry for one test, restored after it: its findings are
    shaped as the response workbench's (``response:<date>`` keys, the response and the course in
    ``detail``), one per scan, read from the scan's note. The registry's own workbenches are
    loaded first, so swimmer's load_all() cannot replace the stand-in."""
    workbench.load_all()
    def findings(file):
        return [Finding(f"response:{e.date}", "time point", OBSERVED, "response", (e.id,),
                        {"value": e.details["value"], "course": e.details["course"]})
                for e in file.active if e.kind == "imaging"] + [
            Finding("response:best:1", "best", OBSERVED, "response", (), {"value": "PR"})]
    monkeypatch.setitem(workbench.REGISTRY, "response", Workbench(
        "response", "Response", (), IMPLEMENTED, lambda f: {}, findings, lambda f: []))


def scan(n, value, course=1):
    return Entry(kind="imaging", name="CT chest", date=day(n),
                 details={"modality": "CT", "value": value, "course": course})


def test_swimmer_reads_response_time_points_when_that_workbench_is_registered(
        response_registered):
    f = make(tx("A", 0), scan(60, "PR"), dates="relative")
    [m] = treatment.swimmer(f)["marks"]
    assert m["kind"] == "response" and m["label"] == "response PR" and m["on_line"] == "Line 1"
    assert m["entry_ids"] == ["e0002"] and m["day"] == treatment.swimmer(f)["bars"][0][
        "start_day"] + 60
    # a second line after progression is the response workbench's course 2
    g = make(tx("A", 0, 80), scan(60, "PD"), tx("B", 90), scan(85, "PD"), scan(150, "PR", 2),
             dates="relative")
    marks = treatment.swimmer(g)["marks"]
    assert [(m["label"], m["on_line"]) for m in marks] == [
        ("response PD", "Line 1"), ("response PD", ""),       # day 85: off treatment
        ("response PR (response course 2)", "Line 2")]


def test_versions_and_withdrawn_entries():
    f = make(tx("A", 0, 30))
    f = add_version(f, [tx("B", 100)], "second line", now=NOW)
    assert numbers(f.at(2)) == [(1, ["a"])] and numbers(f) == [(1, ["a"]), (2, ["b"])]
    f = add_version(f, withdraw=["e0002"], event="wrong", now=NOW)
    assert numbers(f) == [(1, ["a"])]
    assert treatment.summary(f)["count"] == 1


def test_hand_edited_odd_details_do_not_crash():
    f = make(tx("A", 0, 30), tx("B", 50), event(60, "x", type="progression"))
    odd = [replace(f.entries[0], details={"drugs": "not a list", "line": "2", "stopped_for": 5,
                                          "intent": 3}),
           replace(f.entries[1], details=["not", "a", "dict"], name="+ /", date=day(400)),
           replace(f.entries[2], details={"type": ["progression"]})]
    g = replace(f, entries=tuple(odd))
    assert treatment.courses(g)[0] == {"id": "e0001", "name": "A", "drugs": ["a"],
                                       "drugs_from": "split from the name", "alongside": [],
                                       "unread": [], "start": day(0),
                                       "end": day(30), "intent": "", "line": None,
                                       "stopped_for": None}
    assert treatment.courses(g)[1]["drugs"] == []
    for fn in (treatment.lines, treatment.durations, treatment.swimmer, treatment.findings,
               treatment.summary):
        fn(g)
    assert "no drug named" in treatment.findings(g)[1].text
    assert treatment.swimmer(g)["marks"] == []


def test_the_workbench_contract():
    workbench.register(treatment.WORKBENCH)
    wb = workbench.REGISTRY["treatment"]
    assert (wb.key, wb.title, wb.kinds, wb.page) == (
        "treatment", "Treatment", ("treatment",), "app.views.treatment:render")
    assert workbench.for_kind("treatment") is wb
    f = make(tx("A", 0, 90, line=1, stopped_for="progression"), tx("B", 100))
    found = wb.findings(f)
    assert [(x.key, x.evidence) for x in found] == [
        ("treatment:line:1", OBSERVED), ("treatment:line:2", INFERENCE),
        ("treatment:current", INFERENCE)]
    assert found[0].text == (f"Line 1 (stated in the record): a, {day(0)} to {day(90)}; stopped "
                             "for progression.")
    assert found[0].detail["value"] == 90 and "uncertainty_note" not in found[0].detail
    assert "window and gap" in found[1].detail["uncertainty_note"]
    assert found[2].text.startswith("Latest line with no stop date recorded: Line 2")
    assert wb.alerts(f) == []
    assert wb.summary(f)["headline"] == "2 lines of therapy, Line 2 with no stop date recorded"
    assert wb.summary(make(event(0, "x")))["headline"] == "No treatment recorded"
    ended = wb.findings(make(tx("A", 0, 90)))
    assert ended[-1].text.startswith("Every line has a stop date; the latest to end is Line 1")
    rows = wb.methods()
    assert [r["source"] for r in rows[1:-1]] == [r.source for r in treatment.RULES]
    assert rows[-2]["applies_to"] == "every cancer without a rule of its own"
    assert rows[1]["applies_to"] == (
        "metastatic non-small cell lung cancer, the paper's population (files whose cancer is "
        "named non-small cell lung cancer, non-small cell lung, nsclc)")
    # the sentence is built from the rule's own fields, not from NSCLC wording in the code
    other = treatment.LineRule("X", 1, 2, ("x cancer",), treatment.DEFAULT.source)
    assert treatment._applies_to(other) == "files whose cancer is named x cancer"


def test_no_wording_suggests_a_treatment():
    f = make(tx("A", 0, 90, line=1), tx("B", 100), tx("C", None))
    said = [x.text for x in treatment.findings(f)] + treatment.summary(f)["lines"] + [
        r["rule"] + (r["source"].cite if r["source"] else "") for r in treatment.methods()]
    for word in ("recommend", "should", "consider", "next treatment to"):
        assert not any(word in s.lower() for s in said), word
