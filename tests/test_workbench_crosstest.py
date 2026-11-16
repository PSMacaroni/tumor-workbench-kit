"""Across tests: each rule finds its disagreement, an agreeing record gives nothing, withdrawn
entries and other cancers are left out, versions give the answer as of then, and odd hand-edited
details do not crash. All patients here are synthetic, written for the tests."""

import time
from dataclasses import replace

import pytest

from tumorkit import synthetic, workbench
from tumorkit.model import Entry, add_version, new_file
from tumorkit.workbench import crosstest

NOW = "2026-03-01T09:00:00+00:00"


def doc(name, day, *facts):
    return Entry(kind="pathology", name=name, date=day, workbench="documents",
                 details={"doc_type": "pathology report", "text": "",
                          "facts": [{"name": n, "value": v, "sentence": f"{n}: {v}."}
                                    for n, v in facts]})


def lab(day, value, analyte="CA 15-3", high=30.0):
    return Entry(kind="lab", name=analyte, date=day, workbench="labs",
                 details={"analyte": analyte, "value": value, "unit": "U/mL", "low": None,
                          "high": high})


def scan(day, status):
    return Entry(kind="imaging", name="CT chest", date=day, workbench="imaging",
                 details={"read": {"status": status, "new_sites": [], "set_aside": []}})


def seq(sample, day, *variants, assay="Panel A"):
    return Entry(kind="sequencing", name=sample, date=day, workbench="sequencing",
                 details={"sample": sample, "assay": assay, "panel": None,
                          "variants": [{"gene": g, "change": c, "vaf": None}
                                       for g, c in variants]})


def rx(name, day, end=None):
    return Entry(kind="treatment", name=name, date=day, end_date=end,
                 details={"intent": "", "note": ""})


def event(name, day):
    return Entry(kind="event", name=name, date=day, details={"note": ""})


def evidence():
    return Entry(kind="evidence", name="CIViC EID1", details={
        "source": "CIViC", "ref": "EID1", "statement": "A synthetic statement."})


def make(*steps, cancer="breast", profile=None, dates="calendar"):
    """A synthetic file with one version per step (a list of entries)."""
    file = new_file("P-0001", "Synthetic test patient", cancer, kind="synthetic", dates=dates,
                    profile=profile, now=NOW)
    for entries in steps:
        file = add_version(file, entries, now=NOW)
    return file


def rules(file, name):
    return [d for d in crosstest.discrepancies(file) if d["rule"] == name]


def keys(file):
    return {f.key for f in crosstest.findings(file)}


# ------------------------------------------------------------------- 1. document against document

def test_two_documents_that_disagree_are_shown_newest_first_with_both_sentences():
    file = make([doc("Biopsy", "2026-01-05", ("HER2", "positive"))],
                [doc("Excision", "2026-02-10", ("HER2", "negative"))])
    [d] = rules(file, "doc-vs-doc")
    new, old = d["sides"]
    assert (new["says"], old["says"]) == ("negative", "positive")
    assert new["date"] == "2026-02-10" and old["date"] == "2026-01-05"
    assert new["sentence"] == "HER2: negative." and old["sentence"] == "HER2: positive."
    assert d["key"] == "crosstest:doc-vs-doc:HER2"
    assert "Excision" in d["text"] and "Biopsy" in d["text"]


def test_documents_that_agree_or_one_document_give_nothing():
    agree = make([doc("Biopsy", "2026-01-05", ("HER2", "Negative"))],
                 [doc("Excision", "2026-02-10", ("HER2", " negative "))])
    one = make([doc("Biopsy", "2026-01-05", ("Grade", "2"), ("Grade", "3"))])
    assert rules(agree, "doc-vs-doc") == [] and rules(one, "doc-vs-doc") == []


def test_a_withdrawn_document_is_ignored():
    file = make([doc("Biopsy", "2026-01-05", ("HER2", "positive"))],
                [doc("Excision", "2026-02-10", ("HER2", "negative"))])
    newer = file.active[-1].id
    file = add_version(file, withdraw=[newer], event="wrong file", now=NOW)
    assert rules(file, "doc-vs-doc") == []


def test_an_old_version_gives_the_answer_as_of_then():
    file = make([doc("Biopsy", "2026-01-05", ("HER2", "positive"))],
                [doc("Excision", "2026-02-10", ("HER2", "negative"))])
    assert rules(file.at(2), "doc-vs-doc") == []
    assert len(rules(file.at(3), "doc-vs-doc")) == 1


# --------------------------------------------------------------------- 2. document against profile

def test_a_document_that_differs_from_the_profile_is_shown_with_the_profile_side():
    file = make([doc("Excision", "2026-02-10", ("HER2", "positive"))],
                profile={"biomarkers": {"HER2": "negative"}})
    [d] = rules(file, "doc-vs-profile")
    docside, profile = d["sides"]
    assert docside["says"] == "positive" and profile["says"] == "negative"
    assert profile["entry_id"] is None and "version 1" in profile["source"]
    [a] = crosstest.alerts(file)
    assert a.opens == ("documents", docside["entry_id"])


@pytest.mark.parametrize("profile_stage, stated, differ", [
    ("IIA (pT2 pN0)", "Stage IIB", True),
    ("Stage III", "Stage IIB", True),
    ("Stage II", "Stage IIB", False),   # the profile names only the group
    ("cT2 cN0", "Stage IIB", False),    # no stage group to compare with
])
def test_the_stage_is_compared_by_group_and_letter(profile_stage, stated, differ):
    file = make([doc("Excision", "2026-02-10", ("Stage", stated))],
                profile={"stage": profile_stage})
    assert bool(rules(file, "doc-vs-profile")) is differ


def test_a_diagnosis_named_in_more_words_agrees():
    profile = {"diagnosis": "Invasive ductal carcinoma of the left breast"}
    agree = make([doc("Excision", "2026-02-10", ("Diagnosis", "invasive ductal carcinoma"))],
                 profile=profile)
    differ = make([doc("Excision", "2026-02-10", ("Diagnosis", "lobular carcinoma"))],
                  profile=profile)
    assert rules(agree, "doc-vs-profile") == [] and len(rules(differ, "doc-vs-profile")) == 1


def test_two_facts_on_one_profile_field_give_one_key():
    file = make([doc("Excision", "2026-02-10", ("HER2", "positive"), ("her2", "positive"))],
                profile={"biomarkers": {"HER2": "negative"}})
    assert len(rules(file, "doc-vs-profile")) == 1


def test_the_newest_document_is_compared_with_the_profile():
    file = make([doc("Biopsy", "2026-01-05", ("ER", "negative"))],
                [doc("Excision", "2026-02-10", ("ER", "positive"))],
                profile={"biomarkers": {"ER": "positive"}})
    assert rules(file, "doc-vs-profile") == []  # the older one is a document against document


# ---------------------------------------------------------------------- 3. markers against imaging

def rising(cancer="breast"):
    return make([scan("2026-01-20", "stable")], [lab("2026-01-05", 18), lab("2026-02-10", 38)],
                cancer=cancer)


def test_a_marker_rise_while_the_newest_imaging_reads_stable():
    [d] = rules(rising(), "marker-vs-imaging")
    assert d["key"] == "crosstest:marker-vs-imaging:CA 15-3"
    assert d["threshold"].kind == "literature" and "EGTM" in d["threshold"].cite
    labside, scanside = d["sides"]
    assert labside["date"] == "2026-02-10" and scanside["date"] == "2026-01-20"
    [a] = [x for x in crosstest.alerts(rising()) if "marker" in x.key]
    assert a.opens[0] == "labs" and a.consequence == 2 and a.threshold == d["threshold"]


def test_a_rule_for_one_cancer_is_silent_on_another():
    assert rules(rising("colorectal"), "marker-vs-imaging") == []
    assert not any(k.startswith("crosstest:one-value") for k in keys(rising("colorectal")))


def test_a_newer_progression_read_clears_it_and_no_rise_gives_nothing():
    later = add_version(rising(), [scan("2026-02-20", "progression")], now=NOW)
    assert rules(later, "marker-vs-imaging") == []  # CA 15-3 rose, so not "flat or falling"
    flat = make([scan("2026-01-20", "stable")], [lab("2026-01-05", 18), lab("2026-02-10", 19)])
    assert rules(flat, "marker-vs-imaging") == []


def test_progression_while_every_marker_with_a_rule_is_flat_or_falling():
    file = make([lab("2025-12-05", 26), lab("2026-01-10", 24), lab("2026-01-10", 2.0, "CEA", 5),
                 lab("2025-12-05", 2.0, "CEA", 5), scan("2026-02-01", "progression")])
    [d] = rules(file, "marker-vs-imaging")
    assert d["key"] == "crosstest:marker-vs-imaging:progression"
    assert "CA 15-3 26 to 24" in d["text"] and "CEA 2 to 2" in d["text"]
    one_up = add_version(file, [lab("2026-01-20", 2.5, "CEA", 5)], now=NOW)
    assert rules(one_up, "marker-vs-imaging") == []


# ------------------------------------------------------------------------------ 4. variant gone

def test_a_variant_absent_from_a_later_result_of_the_same_assay():
    file = make([seq("T1", "2025-01-10", ("PIK3CA", "p.H1047R"), ("TP53", "p.R175H"))],
                [seq("T2", "2026-01-10", ("PIK3CA", "p.H1047R"))])
    [d] = rules(file, "variant-gone")
    assert d["key"] == "crosstest:variant-gone:TP53:p.R175H"
    assert "same assay" in d["text"] and d["sides"][0]["date"] == "2026-01-10"


def test_different_assays_are_named_because_they_can_explain_it():
    file = make([seq("T1", "2025-01-10", ("TP53", "p.R175H"), assay="Panel A")],
                [seq("P2", "2026-01-10", assay="Plasma panel")])
    [d] = rules(file, "variant-gone")
    assert "the assays differ (Panel A; Plasma panel)" in d["text"]


def test_a_variant_seen_again_gives_nothing():
    file = make([seq("T1", "2025-01-10", ("TP53", "p.R175H"))],
                [seq("T2", "2026-01-10", ("TP53", "p.R175H"), ("ESR1", "p.Y537S"))])
    assert rules(file, "variant-gone") == []


# --------------------------------------------------------------------- 5 and 6. treatment, dates

def test_a_treatment_with_no_end_date_while_a_later_line_started():
    file = make([rx("Letrozole", "2024-07-01"), rx("Fulvestrant", "2026-03-17")])
    [d] = rules(file, "treatment-open")
    assert d["key"] == "crosstest:treatment-open:Letrozole:2024-07-01"
    assert not any("treatment-open" in a.key for a in crosstest.alerts(file))  # not alerted
    ended = make([rx("Letrozole", "2024-07-01", "2026-03-09"), rx("Fulvestrant", "2026-03-17")])
    assert rules(ended, "treatment-open") == []


def test_a_result_dated_before_the_earliest_diagnosis_event():
    file = make([event("Diagnosis: invasive carcinoma", "2026-01-10"), lab("2026-01-03", 18),
                 lab("2026-01-12", 19), evidence()])
    [d] = rules(file, "before-diagnosis")
    assert d["sides"][1]["date"] == "2026-01-03"
    assert rules(make([lab("2026-01-03", 18)]), "before-diagnosis") == []  # no diagnosis event


# -------------------------------------------------------------------------------------- gaps

def test_an_empty_file_lacks_every_kind_of_test_and_the_profile_fields():
    assert keys(make()) == {
        "crosstest:none-recorded:lab", "crosstest:none-recorded:sequencing",
        "crosstest:none-recorded:imaging", "crosstest:none-recorded:document",
        "crosstest:profile-missing:diagnosis", "crosstest:profile-missing:stage"}


def test_evidence_is_not_a_test():
    assert "crosstest:none-recorded:lab" in keys(make([evidence()]))


def test_stale_imaging_is_a_fact_with_a_placeholder_cutoff():
    file = make([scan("2024-12-20", "stable"), lab("2026-02-10", 18), lab("2026-02-20", 18)])
    [g] = [g for g in crosstest.gaps(file) if g["rule"] == "stale"]
    assert g["key"] == "crosstest:stale:imaging" and g["value"] == 14
    assert "14 months old" in g["text"] and "placeholder" in g["text"]
    assert crosstest.STALE_SOURCE.kind == "placeholder"


def test_staleness_in_a_relative_file_counts_to_the_newest_entry():
    file = make([scan("2000-01-10", "stable"), lab("2001-06-01", 18)], dates="relative")
    [g] = [g for g in crosstest.gaps(file) if g["rule"] == "stale"]
    assert g["key"] == "crosstest:stale:imaging" and "day 517" in g["text"]


def test_a_marker_with_one_value_has_no_trend():
    [g] = [g for g in crosstest.gaps(make([lab("2026-01-05", 18)])) if g["rule"] == "one-value"]
    assert g["text"] == "CA 15-3 has 1 dated value; a trend needs two."


# ------------------------------------------------------------------- keys, odd details, contract

def test_keys_are_stable_across_versions():
    file = make([doc("Biopsy", "2026-01-05", ("HER2", "positive"))],
                [doc("Excision", "2026-02-10", ("HER2", "negative"))])
    later = add_version(file, [rx("Letrozole", "2026-02-15")], now=NOW)
    assert "crosstest:doc-vs-doc:HER2" in keys(file) & keys(later)


def edited(file, kind, details):
    """The file with every entry of ``kind`` given ``details``, as a hand edit would (bypassing
    the checks add_version makes)."""
    return replace(file, entries=tuple(replace(e, details=details) if e.kind == kind else e
                                       for e in file.entries))


@pytest.mark.parametrize("kind, details", [
    ("pathology", {"facts": [{"name": "Grade", "value": 3, "sentence": None}]}),
    ("pathology", {"facts": ["Grade 3", None, {"name": 4, "value": "x"}]}),
    ("pathology", {"facts": "Grade 3"}),
    ("imaging", {"read": {"new_sites": []}}),
    ("imaging", {"read": "stable"}),
    ("imaging", {"read": {"status": ["stable"]}}),
    ("sequencing", {"variants": "TP53"}),
    ("sequencing", {"variants": [{"gene": 1}], "assay": 7, "panel": "TP53"}),
])
def test_odd_hand_edited_details_do_not_crash(kind, details):
    file = make([doc("Biopsy", "2026-01-05", ("Grade", "2")), scan("2026-01-20", "stable"),
                 seq("T1", "2025-01-10", ("TP53", "p.R175H"))],
                [doc("Excision", "2026-02-10", ("Grade", "2")), scan("2026-02-20", "stable"),
                 seq("T2", "2026-01-10"), lab("2026-01-05", 18), lab("2026-02-10", 38)],
                profile={"biomarkers": "ER+", "stage": 2})
    file = edited(file, kind, details)
    crosstest.findings(file), crosstest.alerts(file), crosstest.summary(file)


def test_a_fact_value_that_is_a_number_is_compared_as_text():
    file = make([doc("Biopsy", "2026-01-05", ("Grade", "2"))],
                [doc("Excision", "2026-02-10", ("Grade", "3"))])
    file = replace(file, entries=tuple(
        replace(e, details={**e.details, "facts": [{"name": "Grade", "value": 3}]})
        if e.name == "Excision" else e for e in file.entries))
    [d] = rules(file, "doc-vs-doc")
    assert d["sides"][0]["says"] == "3" and d["sides"][0]["sentence"] == ""


def test_a_long_stage_text_is_read_quickly():
    file = make([doc("Excision", "2026-02-10", ("Stage", "Stage IIB"))],
                profile={"stage": "a" * 200_000 + " IIA"})
    start = time.perf_counter()
    assert len(rules(file, "doc-vs-profile")) == 1
    assert time.perf_counter() - start < 1


def test_findings_are_observed_with_unique_keys_and_alerts_cover_rules_one_to_four():
    file = make([doc("Biopsy", "2026-01-05", ("HER2", "positive")), scan("2026-01-20", "stable"),
                 seq("T1", "2025-01-10", ("TP53", "p.R175H")), rx("Letrozole", "2024-07-01")],
                [doc("Excision", "2026-02-10", ("HER2", "negative")), lab("2026-01-05", 18),
                 lab("2026-02-10", 38), seq("T2", "2026-01-10"), rx("Fulvestrant", "2026-01-17")],
                profile={"biomarkers": {"HER2": "positive"}, "diagnosis": "carcinoma",
                         "stage": "II"})
    found = crosstest.findings(file)
    assert all(f.evidence == "observed" and f.workbench == "crosstest" for f in found)
    assert len({f.key for f in found}) == len(found)
    assert {d["rule"] for d in crosstest.discrepancies(file)} == {
        "doc-vs-doc", "doc-vs-profile", "marker-vs-imaging", "variant-gone", "treatment-open"}
    raised = crosstest.alerts(file)
    assert {a.key.split(":")[1] for a in raised} == {
        "doc-vs-doc", "doc-vs-profile", "marker-vs-imaging", "variant-gone"}
    assert all(a.consequence == 2 and a.evidence == "observed" for a in raised)
    [a] = [a for a in raised if a.key == "crosstest:doc-vs-doc:HER2"]
    assert a.opens == ("documents", file.active[4].id) and a.date == "2026-02-10"
    assert crosstest.summary(file)["count"] == len(found)


def test_methods_list_every_rule_and_the_placeholder():
    rows = crosstest.methods()
    names = {r["rule"].split(":")[0] for r in rows}
    assert names == {r.name for r in crosstest.RULES + crosstest.GAP_RULES}
    assert any(r["source"] is not None and r["source"].kind == "placeholder" for r in rows)
    assert any(r["source"] is not None and "EGTM" in r["source"].cite for r in rows)


def test_it_never_runs_the_other_workbenches_through_the_registry(monkeypatch):
    def boom():
        raise AssertionError("crosstest must not call load_all")

    monkeypatch.setattr(workbench, "load_all", boom)
    file = rising()
    crosstest.findings(file), crosstest.alerts(file), crosstest.summary(file), crosstest.methods()


def test_the_workbench_entry():
    wb = crosstest.WORKBENCH
    assert (wb.key, wb.title, wb.kinds, wb.page) == (
        "crosstest", "Across tests", (), "app.views.crosstest:render")


def test_both_synthetic_patients_run_at_every_version():
    out = {}
    for file in synthetic.build():
        for n in range(1, len(file.versions) + 1):
            crosstest.findings(file.at(n)), crosstest.alerts(file.at(n))
        out[file.id] = sorted(a.key for a in crosstest.alerts(file))
    assert out == {"SYN-BREAST-001": ["crosstest:doc-vs-doc:Grade",
                                      "crosstest:doc-vs-doc:Lymphovascular invasion",
                                      "crosstest:doc-vs-doc:Tumor size"],
                   "SYN-CRC-001": []}
