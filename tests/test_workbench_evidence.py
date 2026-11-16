"""The evidence workbench: every finding a hypothesis keyed by source and ref, grouped by what it
is about; no alerts; each source's license and what it sends; odd hand-edited entries do not
crash it."""

from dataclasses import replace

from tumorkit import workbench
from tumorkit.model import HYPOTHESIS, LITERATURE, Entry, add_version, new_file
from tumorkit.workbench import evidence as bench


def ev(source, ref, statement="A synthetic statement.", **about):
    return Entry(kind="evidence", name=f"{source} {ref}", workbench="evidence",
                 details={"source": source, "ref": ref, "statement": statement,
                          "url": f"https://example.org/{ref}", "level": "A" if source == "civic"
                          else "", "about": about, "fetched": "2026-11-16", "license": "CC0"})


def file_with(*entries):
    return add_version(new_file("P-0001", "Synthetic", "melanoma", kind="synthetic"),
                       list(entries), "evidence looked up")


FILE = file_with(
    ev("trials", "NCT00000001", cancer="melanoma"),
    ev("civic", "EID1409", gene="BRAF", change="p.V600E", cancer="melanoma", drug="Vemurafenib"),
    ev("pubmed", "42993853", gene="BRAF", change="p.V600E", cancer="melanoma"),
    ev("vep", "KRAS:p.Gly12Asp", gene="KRAS", change="p.G12D"),
    ev("civic", "EID7"))


def test_it_is_registered_for_evidence_entries():
    wb = workbench.REGISTRY["evidence"]
    assert (wb.key, wb.title, wb.kinds, wb.status) == (
        "evidence", "Evidence", ("evidence",), "implemented")
    assert wb.page == "app.views.evidence:render" and workbench.for_kind("evidence") is wb


def test_every_finding_is_a_hypothesis_keyed_by_source_and_ref_and_grouped_by_variant():
    found = bench.findings(FILE)
    assert [f.key for f in found] == [
        "evidence:civic:EID1409", "evidence:pubmed:42993853", "evidence:vep:KRAS:p.Gly12Asp",
        "evidence:trials:NCT00000001", "evidence:civic:EID7"]
    assert {f.evidence for f in found} == {HYPOTHESIS}
    assert all(f.workbench == "evidence" and len(f.entry_ids) == 1 for f in found)
    assert found[0].text == "CIViC EID1409, level A on BRAF p.V600E: A synthetic statement."
    assert [f.detail["about"] for f in found] == [
        "BRAF p.V600E", "BRAF p.V600E", "KRAS p.G12D", "melanoma (the file's cancer)", bench.OTHER]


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
    )] + [Entry(kind="evidence", name="y", id="e9002", details="not a dict")]
    file = replace(FILE, entries=FILE.entries + tuple(odd))
    found = bench.findings(file)
    keys = [f.key for f in found]
    assert "evidence:mystery:r1" in keys and "evidence:civic:EID2" in keys
    assert len(found) == 7 and all(len(f.text) < 500 for f in found)
    mystery = next(f for f in found if f.key == "evidence:mystery:r1")
    assert mystery.text.startswith("mystery r1 on " + bench.OTHER)
    assert bench.summary(file)["count"] == 7 and bench.alerts(file) == []
