from dataclasses import replace

import pytest

from tumorkit import synthetic
from tumorkit.model import INFERENCE, OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import documents

NOW = "2026-01-01T00:00:00+00:00"


def doc(title, day, facts, kind="pathology"):
    return Entry(kind=kind, name=title, date=day, workbench="documents", result="",
                 details={"doc_type": title, "text": " ".join(s for _, _, s in facts),
                          "facts": [{"name": n, "value": v, "sentence": s} for n, v, s in facts],
                          "pages": 1, "attachment": None, "queued_reason": ""})


def two_reports():
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [
        doc("pathology review", "2026-02-03", [("grade", "3", "Histologic grade 3.")]),
        doc("core biopsy report", "2026-01-12", [("grade", "2", "Grade 2 of 3."),
                                                 ("tumor size", "18 mm", "Tumor size 18 mm.")]),
    ], "two reports", now=NOW)


@pytest.fixture(scope="module")
def patients():
    return {f.id: f for f in synthetic.build()}


def test_two_documents_that_disagree_are_a_conflict():
    f = two_reports()
    [c] = documents.conflicts(f)
    assert c["name"] == "grade" and [v["value"] for v in c["values"]] == ["2", "3"]
    keys = [x.key for x in documents.WORKBENCH.findings(f)]
    assert "doc:grade:conflict" in keys
    [a] = documents.WORKBENCH.alerts(f)
    assert a.consequence == 1 and a.threshold is None and a.evidence == OBSERVED
    assert a.opens == ("documents", "e0001")


def test_a_fact_comes_from_the_newest_document_that_states_it():
    found = {x.key: x for x in documents.WORKBENCH.findings(two_reports())}
    assert found["doc:grade"].detail["value"] == "3" and found["doc:grade"].entry_ids == ("e0001",)
    assert found["doc:tumor size"].entry_ids == ("e0002",)
    assert [x["date"] for x in documents.facts(two_reports())] == [
        "2026-01-12", "2026-01-12", "2026-02-03"]


def test_documents_that_agree_are_no_conflict():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("a", "2026-01-12", [("grade", "2", "Grade 2.")]),
        doc("b", "2026-02-12", [("grade", "2", "Grade 2.")], kind="document")], "v", now=NOW)
    assert documents.conflicts(f) == [] and documents.WORKBENCH.alerts(f) == []
    assert documents.changes(f) == []


def test_names_are_grouped_without_regard_to_case_and_show_the_newest_spelling():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("a", "2026-01-12", [("Grade", "2", "Grade 2.")]),
        doc("b", "2026-02-12", [(" grade ", "3", "grade 3.")])], "v", now=NOW)
    [c] = documents.conflicts(f)
    assert (c["name"], c["key"]) == ("grade", "Grade")
    found = {x.key: x for x in documents.WORKBENCH.findings(f)
             if not x.key.startswith("doc:missing:")}
    assert set(found) == {"doc:Grade", "doc:Grade:conflict", "doc:Grade:change:2026-02-12"}
    assert found["doc:Grade"].text.startswith("grade: 3,")
    assert [a.key for a in documents.WORKBENCH.alerts(f)] == ["doc:Grade:conflict"]


def test_a_fact_that_may_differ_by_specimen_is_a_change_never_a_conflict():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("a", "2026-01-12", [("Tumor size", "2.3 cm", "Tumor size 2.3 cm."),
                                ("Margins", "positive", "Margins: positive.")]),
        doc("b", "2026-02-12", [("Tumor size", "2.6 cm", "Tumor size 2.6 cm."),
                                ("Margins", "negative", "Margins: negative.")])], "v", now=NOW)
    assert documents.conflicts(f) == [] and documents.WORKBENCH.alerts(f) == []
    assert [c["field"] for c in documents.changes(f)] == ["Tumor size", "Margins"]
    assert {"tumor size", "margins"} <= documents.MANY and "laterality" not in documents.MANY


def test_two_sides_conflict_unless_a_report_states_bilateral_disease():
    def two(second):
        return add_version(new_file("P-0001", "x", "breast", now=NOW), [
            doc("a", "2026-01-12", [("Laterality", "left", "Left breast.")]),
            doc("b", "2026-02-12", [("Laterality", second, "Laterality: x.")])], "v", now=NOW)

    assert [c["name"] for c in documents.conflicts(two("right"))] == ["Laterality"]
    assert documents.conflicts(two("bilateral")) == []


def report(day, text, title="report"):
    from tumorkit.intake import facts

    found, aside = facts.read(text, "breast")
    return Entry(kind="pathology", name=title, date=day, workbench="documents",
                 details={"doc_type": title, "text": text, "facts": found, "set_aside": aside})


@pytest.mark.parametrize("text", [
    "Amended report: ER is positive. ER negative was reported in error.",
    "Addendum: ER is positive; the previous result of ER negative was in error.",
    "Revised: ER negative (originally reported as ER positive).",
    "ER positive. Addendum: ER negative. Addendum 2: ER positive on third testing.",
])
def test_an_amended_report_shows_both_values_and_picks_neither(text):
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report("2026-01-12", text)],
                    "v", now=NOW)
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:ER"].detail["value"] in ("positive or negative", "negative or positive")
    assert "neither is picked" in found["doc:ER"].text
    within = found["doc:ER:within:e0001"].text
    assert within.startswith("ER: stated twice with different values in this report (the "
                             "report of 2026-01-12): ")
    assert within.endswith("neither is picked. The report says it was amended: read it.")
    [w] = documents.within(f)
    assert w["amended"] and {v["value"] for v in w["values"]} == {"positive", "negative"}
    # neither value is carried into the changes from report to report
    g = add_version(f, [report("2026-03-01", "ER negative.")], "v", now=NOW)
    assert documents.changes(g) == [] and documents.history(g)[0]["facts"] == {}


@pytest.mark.parametrize("text", [
    "Addendum: ER positive was reported in error; the original result, ER negative, stands.",
    "Original diagnosis: ER positive. Revised diagnosis: ER negative.",
    "ER positive. ER negative. Addendum: see comment.",  # the clause that says so states no fact
])
def test_a_value_the_report_takes_back_is_never_the_only_one_and_the_report_is_amended(text):
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report("2026-01-12", text)],
                    "v", now=NOW)
    [w] = documents.within(f)
    assert set(w) == {"name", "key", "entry_id", "date", "amended", "values"}
    assert (w["name"], w["key"], w["entry_id"], w["date"], w["amended"]) == (
        "ER", "ER", "e0001", "2026-01-12", True)
    assert [set(v) for v in w["values"]] == [{"value", "sentence", "correction"}] * 2
    assert {v["value"] for v in w["values"]} == {"positive", "negative"}
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:ER:within:e0001"].text.endswith("The report says it was amended: read it.")


def test_a_value_called_earlier_is_shown_beside_the_other_without_an_amended_note():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report(
        "2026-01-12", "ER negative. Previously reported: ER positive.")], "v", now=NOW)
    [w] = documents.within(f)
    assert not w["amended"] and [v["value"] for v in w["values"]] == ["negative", "positive"]
    assert "amended" not in {x.key: x for x in documents.WORKBENCH.findings(f)}[
        "doc:ER:within:e0001"].text
    # alone, the earlier value is set aside and nothing is read
    g = add_version(new_file("P-0002", "x", "breast", now=NOW), [report(
        "2026-01-12", "Previously reported: ER positive.")], "v", now=NOW)
    assert documents.facts(g) == [] and documents.within(g) == []


def test_one_value_in_an_amended_report_carries_the_note_and_a_value_taken_back_is_not_read():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report(
        "2026-01-12", "Addendum: ER negative on repeat testing. PR positive was reported in "
                      "error; the correct result is negative.")], "v", now=NOW)
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:ER"].text == (
        'ER: negative, stated in the report of 2026-01-12. "Addendum: ER negative on repeat '
        'testing." The report says it was amended: read it.')
    assert "doc:PR" not in found and documents.within(f) == []
    assert [a["name"] for a in f.active[0].details["set_aside"]] == ["PR"]


def test_three_values_in_one_report_say_stated_three_times():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report(
        "2026-01-12", "Nottingham grade 1. Second focus: Nottingham grade 2. Third focus: "
                      "Nottingham grade 3.")], "v", now=NOW)
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:Grade:within:e0001"].text.startswith(
        "Grade: stated three times with different values in this report (the report of "
        "2026-01-12): ")
    assert found["doc:Grade:within:e0001"].text.endswith("none is picked.")
    assert found["doc:Grade"].text == ("Grade: stated as 1 and as 2 and as 3 in the report of "
                                       "2026-01-12; none is picked.")
    assert found["doc:Grade"].detail["value"] == "1 or 2 or 3"


def test_a_plan_revised_and_a_corrected_history_are_still_context():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report(
        "2026-01-12", "HER2 negative. Treatment plan revised: will undergo neoadjuvant therapy if "
                      "HER2 positive. Clinical history (revised): left breast carcinoma, ER "
                      "positive, diagnosed in 2015.")], "v", now=NOW)
    assert [(x["name"], x["value"]) for x in documents.facts(f)] == [("HER2", "negative")]
    assert documents.within(f) == []


def test_two_values_in_one_report_without_a_correction_are_both_shown_and_neither_picked():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [report(
        "2026-01-12", "Nottingham grade 2. Second focus: Nottingham grade 3.")], "v", now=NOW)
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:Grade"].text == ("Grade: stated as 2 and as 3 in the report of "
                                       "2026-01-12; neither is picked.")
    assert "stated twice with different values" in found["doc:Grade:within:e0001"].text
    assert not documents.within(f)[0]["amended"]
    assert "amended" not in found["doc:Grade:within:e0001"].text


def test_a_bilateral_report_stops_the_laterality_conflict_and_a_procedure_does_not():
    def two(third):
        return add_version(new_file("P-0001", "x", "breast", now=NOW), [
            report("2026-01-12", "Left breast, core biopsy."),
            report("2026-01-13", "Right breast, core biopsy."),
            report("2026-02-12", third)], "v", now=NOW)

    assert documents.conflicts(two("Bilateral breast carcinoma.")) == []
    for third in ("Clinical: bilateral breast MRI.", "Bilateral breast reduction specimens.",
                  "Prophylactic bilateral mastectomy for left breast carcinoma.",
                  "Bilateral tumor-free margins.", "Bilateral breast cancer screening.",
                  "Bilateral breast cancer risk assessment."):
        assert [c["name"] for c in documents.conflicts(two(third))] == ["Laterality"], third


def test_a_component_score_conflict_is_a_finding_without_an_alert_of_its_own():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("a", "2026-01-12", [("Mitotic count score", "1", "Mitoses 1.")]),
        doc("b", "2026-02-12", [("Mitotic count score", "2", "Mitoses 2.")])], "v", now=NOW)
    assert "doc:Mitotic count score:conflict" in {x.key for x in documents.WORKBENCH.findings(f)}
    assert documents.WORKBENCH.alerts(f) == []


def test_a_backdated_spelling_keeps_the_rule_sets_key():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("b", "2026-02-12", [("Grade", "2", "Nottingham grade 2.")]),
        doc("a", "2025-01-12", [("GRADE", "3", "NOTTINGHAM GRADE 3.")])], "v", now=NOW)
    keys = {x.key for x in documents.WORKBENCH.findings(f)}
    assert {"doc:Grade", "doc:Grade:conflict"} <= keys and "doc:GRADE" not in keys
    odd = add_version(new_file("P-0002", "x", "breast", now=NOW),
                      [doc("a", "2026-01-12", [("Odd Name", "1", "x.")])], "v", now=NOW)
    assert "doc:Odd Name" in {x.key for x in documents.WORKBENCH.findings(odd)}


def test_changes_and_history_follow_the_dated_reports():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("biopsy", "2026-01-12", [("ER", "positive", "ER positive.")]),
        doc("undated note", None, [("ER", "negative", "ER negative.")], kind="document"),
        doc("excision", "2026-03-01", [("ER", "negative", "ER negative.")]),
        doc("recurrence", "2026-06-01", [("ER", "negative", "ER negative.")])], "v", now=NOW)
    assert [h["title"] for h in documents.history(f)] == ["biopsy", "excision", "recurrence"]
    assert documents.changes(f) == [{
        "field": "ER", "from": "positive", "to": "negative", "from_entry": "e0001",
        "to_entry": "e0003", "from_date": "2026-01-12", "to_date": "2026-03-01", "key": "ER"}]
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    change = found["doc:ER:change:2026-03-01"]
    assert change.evidence == OBSERVED and change.entry_ids == ("e0001", "e0003")
    assert change.text == ("ER changed from positive in the biopsy of 2026-01-12 to negative in "
                           "the excision of 2026-03-01.")


def test_both_synthetic_patients_keep_their_keys_and_run_at_every_version(patients):
    for file in patients.values():
        for n in range(1, len(file.versions) + 1):
            past = file.at(n)
            documents.WORKBENCH.findings(past), documents.WORKBENCH.alerts(past)
            documents.WORKBENCH.summary(past)
            # a biopsy alone is not asked for margins, nodes, pT or pN
            assert documents.missing(past) == [] and documents.unclear(past) == [], (file.id, n)
    breast = {x.key for x in documents.WORKBENCH.findings(patients["SYN-BREAST-001"])}
    # the keys of 0.1 stay; tumor size may differ between a biopsy and an excision (MANY)
    assert {"doc:Grade", "doc:Tumor size", "doc:Lymphovascular invasion", "doc:ER", "doc:ER %",
            "doc:PR", "doc:PR %", "doc:HER2", "doc:HER2 IHC", "doc:Ki-67", "doc:Margins",
            "doc:pT", "doc:pN", "doc:Grade:conflict",
            "doc:Lymphovascular invasion:conflict"} <= breast
    assert "doc:Tumor size:conflict" not in breast
    assert {f"doc:{n}:change:2024-04-15" for n in (
        "Grade", "Lymphovascular invasion", "Tumor size", "Specimen", "Nuclear pleomorphism score",
        "Mitotic count score")} <= breast
    assert not any(k.startswith(("doc:missing:", "doc:set aside:")) for k in breast)
    assert [a.key for a in documents.WORKBENCH.alerts(patients["SYN-BREAST-001"])] == [
        "doc:Grade:conflict", "doc:Lymphovascular invasion:conflict"]
    crc = patients["SYN-CRC-001"]
    assert {x.key for x in documents.WORKBENCH.findings(crc)} == {"doc:Grade"}
    assert documents.missing(crc) == []                # no core list for colorectal


def test_the_offsets_of_every_fact_the_route_wrote_are_its_sentence(patients):
    file = patients["SYN-BREAST-001"]
    rows = documents.facts(file)
    assert len(rows) >= 30
    for f in rows:
        text = file.entry(f["entry_id"]).details["text"]
        assert text[f["start"]:f["end"]] == f["sentence"]
        assert f["field"] and f["rule"]


def test_a_withdrawn_report_states_nothing():
    f = two_reports()
    g = add_version(f, withdraw=("e0001",), event="wrong patient", now=NOW)
    assert documents.conflicts(g) == [] and documents.WORKBENCH.alerts(g) == []
    assert [x["entry_id"] for x in documents.facts(g)] == ["e0002", "e0002"]
    assert documents.search(g, "histologic") == []
    assert documents.conflicts(g.at(2)) == documents.conflicts(f)


def test_core_facts_no_pathology_report_states_are_listed_for_a_cancer_with_a_core_list():
    biopsy = doc("biopsy", "2026-01-12", [("Grade", "2", "Nottingham grade 2."),
                                          ("er", "positive", "ER positive.")])
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [biopsy], "v", now=NOW)
    gaps = documents.missing(f)
    # a biopsy is not asked for what only a resection states
    assert gaps == ["Histologic type", "Tumor size", "Lymphovascular invasion", "PR", "HER2",
                    "Ki-67"]
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert found["doc:missing:HER2"].evidence == OBSERVED
    assert found["doc:missing:HER2"].text.startswith(
        "The rules found no statement of HER2 in this file's pathology reports")
    assert "6 core facts not found by the rules" in documents.WORKBENCH.summary(f)["headline"]
    excision = doc("excision", "2026-02-12", [("Specimen", "lumpectomy", "Lumpectomy.")])
    g = add_version(f, [excision], "v", now=NOW)
    assert {"Margins", "pT", "pN", "Lymph nodes examined"} <= set(documents.missing(g))
    # a clinic note is not a pathology report
    note = add_version(new_file("P-0004", "x", "breast", now=NOW),
                       [doc("note", "2026-01-12", [("ER", "positive", "ER positive.")],
                            kind="document")], "v", now=NOW)
    assert documents.missing(note) == []


def test_a_core_fact_only_set_aside_is_not_missing():
    e = doc("biopsy", "2026-01-12", [("Grade", "2", "Nottingham grade 2.")])
    e = replace(e, details={**e.details, "set_aside": [
        {"name": "HER2", "value": "positive", "sentence": "If HER2 positive, discuss.",
         "why": "context"}]})
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [e], "v", now=NOW)
    assert "HER2" not in documents.missing(f) and documents.unclear(f) == ["HER2"]
    found = {x.key: x for x in documents.WORKBENCH.findings(f)}
    assert "see set aside" in found["doc:set aside:HER2"].text
    other = add_version(new_file("P-0002", "x", "lung", now=NOW),
                        [doc("biopsy", "2026-01-12", [("Grade", "2", "Grade 2.")])], "v", now=NOW)
    assert documents.missing(other) == []
    assert documents.missing(new_file("P-0003", "x", "breast", now=NOW)) == []


def test_search_finds_every_word_or_a_synonym_with_its_spans(patients):
    file = patients["SYN-BREAST-001"]
    hits = documents.search(file, "what does the estrogen receptor say")
    assert [h["sentence"] for h in hits] == ["Estrogen receptor: positive (95%, Allred 8)."]
    [h] = hits
    text = file.entry(h["entry_id"]).details["text"]
    assert text[h["start"]:h["end"]] == h["sentence"]
    assert [text[a:b] for a, b in h["spans"]] == ["Estrogen", "receptor"]
    # "ER" finds its synonym, never the "er" inside "HER2" or "receptor"
    assert [h["sentence"] for h in documents.search(file, "ER")] == [h["sentence"]]
    assert {h["title"] for h in documents.search(file, "lymphovascular")} == {"pathology report"}
    assert documents.search(file, "") == documents.search(file, None) == []
    assert documents.search(file, "the of") == []


def test_highlight_merges_spans_and_skips_bad_ones():
    assert documents.highlight("abcdef", [(1, 3), (2, 4), (5, 9), ("x", 2), (3,)]) == [
        ("a", False), ("bcd", True), ("ef", False)]
    assert documents.highlight("", None) == []


def test_agreement_sets_a_reader_beside_the_documented_facts():
    e = two_reports().entry("e0002")
    assert documents.agreement(e) == []

    def reader(text):
        return [{"name": "Grade", "value": "2"}, {"name": "Tumor size", "value": "20 mm"},
                {"name": "pT", "value": "pT1c"}, "junk", {"name": 3}]

    rows = {r["name"]: r for r in documents.agreement(e, reader)}
    assert {k: r["kind"] for k, r in rows.items()} == {
        "grade": "agree", "tumor size": "disagree", "pT": "model-read only"}
    assert rows["grade"]["documented_label"] == OBSERVED
    assert rows["grade"]["model_label"] == INFERENCE

    def broken(text):
        raise RuntimeError("model not loaded")

    [r] = documents.agreement(e, broken)
    assert r["kind"] == "refused" and "model not loaded" in r["why"]


def test_an_empty_report_and_odd_hand_edited_details_raise_nothing():
    empty = add_version(new_file("P-0001", "x", "breast", now=NOW), [Entry(
        kind="document", name="note", date="2026-01-01", workbench="documents",
        details={"doc_type": "note", "text": "", "facts": []})], "v", now=NOW)
    assert documents.facts(empty) == [] and documents.missing(empty) == []
    assert documents.WORKBENCH.summary(empty)["count"] == 1
    f = two_reports()
    odd = replace(f.entries[0], details={"doc_type": 7, "text": None, "facts": [
        "junk", {"name": None, "value": "3"}, {"name": "Grade", "value": ["3"]},
        {"name": "Grade", "value": "3", "sentence": 5, "start": 2, "end": 999}]})
    g = replace(f, entries=(odd, *f.entries[1:]))
    [row] = [r for r in documents.facts(g) if r["entry_id"] == "e0001"]
    assert (row["sentence"], row["start"], row["end"]) == ("", None, None)
    documents.WORKBENCH.findings(g), documents.WORKBENCH.alerts(g), documents.history(g)
    documents.search(g, "grade"), documents.agreement(odd, lambda t: []), documents.changes(g)
    other = replace(f.entries[0], details={"facts": "not a list"})
    assert documents.facts(replace(f, entries=(other,))) == []


def test_methods_name_the_rule_set_and_where_the_core_list_comes_from():
    from tumorkit.intake import facts

    rules = documents.methods()
    assert facts.RULES_VERSION in rules[0]["rule"]
    assert all(r["source"] is None and r["status"] == "implemented" for r in rules)
    assert "MuFFLe++" in rules[-1]["applies_to"]
