"""The evidence workbench: every finding keyed by source and ref, grouped by what it is about,
a hypothesis (a model inference for VEP, with its predictors); no alerts; each source's license
and what it sends; odd hand-edited entries do not crash it."""

from dataclasses import replace

from tumorkit import workbench
from tumorkit.model import HYPOTHESIS, INFERENCE, LITERATURE, Entry, add_version, new_file
from tumorkit.workbench import evidence as bench


def ev(source, ref, statement="A synthetic statement.", extra=None, **about):
    return Entry(kind="evidence", name=f"{source} {ref}", workbench="evidence",
                 details={"source": source, "ref": ref, "statement": statement,
                          "url": f"https://example.org/{ref}", "level": "A" if source == "civic"
                          else "", "about": about, "fetched": "2026-11-16", "license": "CC0",
                          **(extra or {})})


SCORES = {"SIFT": {"score": 0.02, "call": "deleterious_low_confidence"},
          "AlphaMissense": {"score": 0.99, "call": "likely_pathogenic"}}


def file_with(*entries):
    return add_version(new_file("P-0001", "Synthetic", "melanoma", kind="synthetic"),
                       list(entries), "evidence looked up")


FILE = file_with(
    ev("trials", "NCT00000001", cancer="melanoma"),
    ev("civic", "EID1409", gene="BRAF", change="p.V600E", cancer="melanoma", drug="Vemurafenib"),
    ev("pubmed", "42993853", gene="BRAF", change="p.V600E", cancer="melanoma"),
    ev("vep", "KRAS:p.Gly12Asp", extra={"scores": SCORES}, gene="KRAS", change="p.G12D"),
    ev("civic", "EID7"))


def test_it_is_registered_for_evidence_entries():
    wb = workbench.REGISTRY["evidence"]
    assert (wb.key, wb.title, wb.kinds, wb.status) == (
        "evidence", "Evidence", ("evidence",), "implemented")
    assert wb.page == "app.views.evidence:render" and workbench.for_kind("evidence") is wb


def test_findings_are_keyed_by_source_and_ref_and_grouped_by_variant():
    found = bench.findings(FILE)
    assert [f.key for f in found] == [
        "evidence:civic:EID1409", "evidence:pubmed:42993853", "evidence:vep:KRAS:p.Gly12Asp",
        "evidence:trials:NCT00000001", "evidence:civic:EID7"]
    assert [f.evidence for f in found] == [HYPOTHESIS, HYPOTHESIS, INFERENCE, HYPOTHESIS,
                                           HYPOTHESIS]
    assert all(f.workbench == "evidence" and len(f.entry_ids) == 1 for f in found)
    assert found[0].text == ("CIViC EID1409, level A on BRAF p.V600E (profile not given): "
                             "A synthetic statement.")
    assert [f.detail["about"] for f in found] == [
        "BRAF p.V600E", "BRAF p.V600E", "KRAS p.G12D", "melanoma (the file's cancer)", bench.OTHER]


def test_a_vep_finding_is_a_model_inference_carrying_each_predictor_as_its_uncertainty():
    (f,) = [f for f in bench.findings(FILE) if f.key.startswith("evidence:vep:")]
    assert f.evidence == INFERENCE
    assert f.detail["uncertainty"] == {
        "SIFT": {"call": "deleterious_low_confidence", "score": 0.02},
        "AlphaMissense": {"call": "likely_pathogenic", "score": 0.99}}
    vep = next(e for e in FILE.active if e.details["source"] == "vep")
    assert bench.particulars(vep) == ("SIFT deleterious low confidence 0.02 · AlphaMissense "
                                      "likely pathogenic 0.99")


def test_a_compound_civic_profile_is_marked_in_the_finding_and_the_row():
    file = file_with(ev("civic", "EID5", extra={
        "profile": "BRAF V600E AND BRAF Amplification", "match": "compound profile",
        "disease": "Skin Melanoma"}, gene="BRAF", change="p.V600E"))
    (f,) = bench.findings(file)
    assert f.text.startswith("CIViC EID5, level A on BRAF p.V600E (compound profile: BRAF V600E "
                             "AND BRAF Amplification) in Skin Melanoma: ")
    assert bench.particulars(file.active[0]) == (
        "profile: BRAF V600E AND BRAF Amplification (compound profile) · disease: Skin Melanoma "
        "· level A: validated association")


def test_a_trial_row_shows_its_conditions_and_the_date_of_the_registrys_data():
    trial = ev("trials", "NCT00000009", extra={"conditions": ["Breast Cancer", "Lactation"],
                                              "data_timestamp": "2026-11-13T10:00:06"})
    assert bench.particulars(trial) == ("conditions: Breast Cancer; Lactation · registry data "
                                        "of 2026-11-13T10:00:06")
    assert bench.particulars(ev("trials", "NCT1")) == "conditions: not given"


def test_no_alerts_and_a_summary_for_the_card():
    assert bench.alerts(FILE) == []
    s = bench.summary(FILE)
    assert s["count"] == 5
    assert s["headline"] == "5 evidence items on 4 topics, for clinician review"
    assert s["lines"][0] == "BRAF p.V600E: CIViC 1, PubMed 1"
    assert bench.summary(new_file("P-0002", "x", "breast")) == {
        "headline": "No evidence looked up", "lines": [], "count": 0}


def test_methods_list_each_source_with_its_license_and_what_it_sends():
    rows = bench.methods()
    assert len(rows) == 4
    for row, name in zip(rows, ("CIViC", "ClinicalTrials.gov", "Ensembl VEP", "PubMed"),
                         strict=True):
        assert row["rule"].startswith(f"{name}: ") and "sends" in row["rule"]
        label = "model inference" if name == "Ensembl VEP" else "hypothesis"
        assert f"as a {label};" in row["rule"]
        assert row["source"].kind == LITERATURE and "license" in row["source"].cite
    assert "CC0" in rows[0]["source"].cite


def test_a_withdrawn_item_stops_counting():
    gone = add_version(FILE, withdraw=[FILE.entries[0].id], event="withdrawn")
    assert "evidence:trials:NCT00000001" not in {f.key for f in bench.findings(gone)}


def test_an_item_saved_twice_is_one_finding_naming_both_entries():
    twice = add_version(FILE, [ev("civic", "EID1409", gene="BRAF", change="p.V600E")], "again")
    (f,) = [f for f in bench.findings(twice) if f.key == "evidence:civic:EID1409"]
    assert len(f.entry_ids) == 2


def test_odd_hand_edited_entries_do_not_crash_it():
    odd = [Entry(kind="evidence", name="x", id="e9001", details=d) for d in (
        {"source": 5, "ref": "r", "statement": "s"},
        {"source": "civic", "ref": "", "statement": "s"},
        {"source": "civic", "ref": "EID1"},
        {"source": "mystery", "ref": "r1", "statement": "s", "about": "BRAF", "level": 3},
        {"source": "civic", "ref": "EID2", "statement": "s" * 5000,
         "about": {"gene": ["BRAF"], "cancer": 7}},
        {"source": "vep", "ref": "X:p.A1B", "statement": "s",
         "scores": {"SIFT": {"score": 10 ** 400}, 5: "x", "PolyPhen": "high"}},
        {"source": "trials", "ref": "NCT2", "statement": "s", "conditions": "Breast"},
    )] + [Entry(kind="evidence", name="y", id="e9002", details="not a dict")]
    file = replace(FILE, entries=FILE.entries + tuple(odd))
    found = bench.findings(file)
    keys = [f.key for f in found]
    assert "evidence:mystery:r1" in keys and "evidence:civic:EID2" in keys
    assert len(found) == 9 and all(len(f.text) < 500 for f in found)
    mystery = next(f for f in found if f.key == "evidence:mystery:r1")
    assert mystery.text.startswith("mystery r1 on " + bench.OTHER)
    vep = next(f for f in found if f.key == "evidence:vep:X:p.A1B")
    assert vep.detail["uncertainty"] == {"SIFT": {"call": "", "score": None}}
    rows = [e for e in file.active if isinstance(e.details, dict)]
    assert all(isinstance(bench.particulars(e), str) for e in rows)  # never raises
    assert bench.summary(file)["count"] == 9 and bench.alerts(file) == []


def test_a_civic_item_without_a_profile_says_so():
    file = file_with(ev("civic", "EID8", extra={"match": "another profile", "profile": ""},
                        gene="BRAF", change="p.V600E"))
    (f,) = bench.findings(file)
    assert "(profile not given)" in f.text and "another profile: )" not in f.text
    assert bench.particulars(file.active[0]).startswith("profile not given")
