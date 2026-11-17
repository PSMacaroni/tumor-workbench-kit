import io
import sys
import time

import pytest

from tumorkit.intake import document, facts, ingest
from tumorkit.model import QUEUED, new_file
from tumorkit.store import Store


def pdf(text: str | None = None) -> bytes:
    """A one-page PDF, with a text layer when ``text`` is given, else blank like a scan."""
    from pypdf import PdfWriter
    from pypdf.generic import DecodedStreamObject, DictionaryObject, NameObject

    w = PdfWriter()
    page = w.add_blank_page(612, 792)
    if text is not None:
        font = DictionaryObject({NameObject("/Type"): NameObject("/Font"),
                                 NameObject("/Subtype"): NameObject("/Type1"),
                                 NameObject("/BaseFont"): NameObject("/Helvetica")})
        page[NameObject("/Resources")] = DictionaryObject(
            {NameObject("/Font"): DictionaryObject({NameObject("/F1"): font})})
        stream = DecodedStreamObject()
        stream.set_data(f"BT /F1 12 Tf 72 720 Td ({text}) Tj ET".encode())
        page.replace_contents(stream)
    out = io.BytesIO()
    w.write(out)
    return out.getvalue()


def named(found) -> dict:
    return {f["name"]: f["value"] for f in found}


def test_a_pathology_report_gives_its_facts_with_the_sentence_behind_each():
    r = document.read(document.ADAPTER.example, filename="path.txt", date="2026-01-10",
                      doc_type="pathology report", cancer="breast")
    e = r.entries[0]
    assert (e.kind, e.workbench, e.date, e.name, e.status) == (
        "pathology", "documents", "2026-01-10", "path.txt", "implemented")
    got = named(e.details["facts"])
    assert got == {"Laterality": "left", "Specimen": "core needle biopsy", "Grade": "2",
                   "Histologic type": "invasive ductal carcinoma", "Tubule formation score": "3",
                   "Nuclear pleomorphism score": "2", "Mitotic count score": "1",
                   "Tumor size": "1.8 cm", "Lymphovascular invasion": "absent",
                   "ER": "positive", "ER %": "90%", "ER Allred score": "8", "PR": "positive",
                   "PR %": "40%", "HER2": "negative", "HER2 IHC": "1+", "Ki-67": "15%"}
    size = next(f for f in e.details["facts"] if f["name"] == "Tumor size")
    assert size["sentence"] == "Tumor size: 1.8 cm."
    assert (size["field"], size["rule"]) == ("size", "general/size")
    text = e.details["text"]
    assert all(text[f["start"]:f["end"]] == f["sentence"] for f in e.details["facts"])
    assert e.details["set_aside"] == [] and e.details["rules"] == facts.RULES_VERSION
    assert e.details["text"].startswith("Synthetic example") and e.details["pages"] is None
    assert (e.details["doc_type"], e.details["attachment"], e.details["queued_reason"]) == (
        "pathology report", None, "")
    assert "Grade: 2" in e.result


def test_the_route_stores_what_was_set_aside_and_the_model_accepts_the_offsets(tmp_path):
    text = (b"Synthetic note.\n\nTumor   size:\t2.6 cm. Possibly margins involved. "
            b"No lymphovascular invasion.")
    r = document.read(text, filename="n.txt", cancer="breast")
    d = r.entries[0].details
    assert d["set_aside"] == [{"name": "Margins", "value": "positive",
                               "sentence": "Possibly margins involved.", "why": "hedged"}]
    for f in d["facts"]:
        assert " ".join(d["text"][f["start"]:f["end"]].split()) == f["sentence"]
    s = Store(tmp_path)
    g, _ = ingest(s.new("First", "breast"), r, "note", store=s)  # add_version checks offsets
    assert g.active[0].details["facts"] == d["facts"]


def test_the_kind_follows_the_doc_type_and_the_cancer_follows_the_file():
    f = new_file("P-1", "c", "breast")
    e = document.read(b"Clinic note. ER positive (90%).", file=f, title="Note").entries[0]
    assert (e.kind, e.name, e.details["doc_type"]) == ("document", "Note", "report")
    assert named(e.details["facts"]) == {"ER": "positive", "ER %": "90%"}


def test_breast_facts_only_for_breast():
    text = "ER positive (90%). Tumor size: 2.1 cm. Margins: negative. 2/14 lymph nodes."
    assert named(facts.find(text, "breast"))["ER"] == "positive"
    general = named(facts.find(text, "colorectal"))
    assert "ER" not in general and general == {"Tumor size": "2.1 cm", "Margins": "negative",
                                               "Lymph nodes positive": "2",
                                               "Lymph nodes examined": "14"}
    assert named(facts.find(text)) == general
    assert set(facts.RULES) >= {"general", "breast"}


def test_the_general_rules_read_stage_grade_and_nodes():
    text = ("Adenocarcinoma, moderately differentiated. pT3 pN1b. AJCC stage IIIB. "
            "Lymphovascular invasion: present. Lymph nodes examined: 22.")
    assert named(facts.find(text, "colorectal")) == {
        "Grade": "2", "pT": "pT3", "pN": "pN1b", "Stage": "Stage IIIB",
        "Lymphovascular invasion": "present", "Lymph nodes examined": "22"}
    assert named(facts.find("Diagnosed at stage II.")) == {"Stage": "Stage II"}


def test_negated_and_hedged_sentences_state_no_fact():
    text = ("Tumor size possibly 2 cm. No evidence that margins are positive. "
            "HER2 positive is not seen. No lymphovascular invasion. ER positive?")
    assert named(facts.find(text, "breast")) == {"Lymphovascular invasion": "absent"}
    # the negation window (80 characters) starts inside "piano": its tail "no" is not a "no"
    text = "piano " + "w" * 76 + " margins are positive."
    assert text.index("margins") - facts.WINDOW == 3
    assert named(facts.find(text)) == {"Margins": "positive"}


@pytest.mark.parametrize("text, absent, kept", [
    ("ER negative, PR positive (40%).", "ER %", {"ER": "negative", "PR": "positive",
                                                 "PR %": "40%"}),
    ("Grade 3 neutropenia after cycle 2.", "Grade", {}),
    ("Margins involved by invasive carcinoma: none.", "Margins", {}),
    ("T Stage: 2.", "Stage", {}),
])
def test_the_rules_keep_the_muffle_guards(text, absent, kept):
    got = named(facts.find(text, "breast"))
    assert absent not in got and got == kept


@pytest.mark.parametrize("text", [
    "Margins" + " " * 800 + "x",
    "AJCC stage" + " " * 800 + "x",
    "Ki-67" + " " * 800 + "x",
    "Lymphovascular invasion" + " " * 800 + "x",
    "Possible " + "ER positive (90%) " * 2300,          # a 40,000-character hedged clause
])
def test_crafted_text_returns_quickly(text):
    start = time.perf_counter()
    facts.find(text, "breast")
    assert time.perf_counter() - start < 1.0


def test_a_long_clause_is_never_cut_inside_a_hyphenated_word():
    # 491 characters of filler, so a cut at the hyphen would fit "lympho-" in the first piece
    text = "a " * 246 + "lympho-vascular invasion present " + "b " * 30
    pieces = facts.clauses(text)
    assert len(pieces) == 2 and all(len(p) <= facts.MAX_CLAUSE for p in pieces)
    assert pieces[1].startswith("lympho-vascular")
    assert {"name": "Lymphovascular invasion", "value": "present", "sentence": pieces[1]} in (
        {k: f[k] for k in ("name", "value", "sentence")} for f in facts.find(text))


def test_a_scanned_pdf_is_queued_and_an_ocr_function_reads_it(tmp_path):
    scan = pdf()
    r = document.read(scan, filename="scan.pdf", date="2026-01-10")
    e = r.entries[0]
    assert e.status == QUEUED and e.details["attachment"] == "blob:0"
    assert e.details["queued_reason"] == "no text layer; needs a reader"
    assert e.details["pages"] == 1 and e.details["facts"] == [] and r.blobs["blob:0"] == scan
    s = Store(tmp_path)
    g, _ = ingest(s.new("First", "breast"), r, "scan", store=s)
    assert s.attachment(g.active[0].details["attachment"]) == scan
    read = document.read(scan, cancer="breast", ocr=lambda data: "Ki-67: 30%. Histologic grade 3.")
    e = read.entries[0]
    assert e.status == "implemented" and named(e.details["facts"]) == {"Ki-67": "30%", "Grade": "3"}
    assert e.details["attachment"] is None and read.blobs == {}
    long = document.read(scan, ocr=lambda data: "x" * (document.MAX_CHARS + 1))
    assert long.entries == [] and "the limit is 200,000" in long.rejected[0].reason


def test_a_long_pdf_is_read_to_200_pages_with_a_note():
    from pypdf import PdfWriter

    w, out = PdfWriter(), io.BytesIO()
    for _ in range(document.MAX_PAGES + 1):
        w.add_blank_page(612, 792)
    w.write(out)
    r = document.read(out.getvalue(), filename="long.pdf")
    assert r.entries[0].details["pages"] == 201 and r.notes == [
        "the PDF has 201 pages; only the first 200 were read"]
    assert document.read(pdf(), filename="short.pdf").notes == []


def test_a_failing_reader_is_refused_with_its_reason():
    def broken(data):
        raise RuntimeError("model not loaded")

    r = document.read(pdf(), filename="scan.pdf", ocr=broken)
    assert r.entries == [] and "model not loaded" in r.rejected[0].reason


def test_a_pdf_with_a_text_layer_is_read():
    e = document.read(pdf("Tumor size: 3.2 cm."), filename="r.pdf").entries[0]
    assert named(e.details["facts"]) == {"Tumor size": "3.2 cm"} and e.details["pages"] == 1


def test_a_pdf_without_pypdf_is_refused_naming_the_package(monkeypatch):
    scan = pdf()
    monkeypatch.setitem(sys.modules, "pypdf", None)
    r = document.read(scan, filename="scan.pdf")
    assert r.entries == [] and "pypdf" in r.rejected[0].reason
    assert document.read(b"Grade 2.", filename="r.txt").entries   # text needs no package


def test_a_broken_pdf_and_a_bad_date_are_refused():
    assert "could not be read" in document.read(b"%PDF-1.7 broken").rejected[0].reason
    assert "not a date" in document.read(b"Grade 2.", date="soon").rejected[0].reason
    assert document.ADAPTER.accepts("report.pdf", b"%PDF")
    assert document.ADAPTER.accepts("n.txt", b"")
    assert not document.ADAPTER.accepts("labs.csv", b"date,analyte")
