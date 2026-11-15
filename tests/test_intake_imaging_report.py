import io
import time

import pytest

from tumorkit.intake import imaging_report
from tumorkit.intake.imaging_report import imaging_read


@pytest.mark.parametrize("text, status, sites", [
    ("Interval development of new hepatic lesions, consistent with progression.",
     "progression", ["Liver"]),
    ("No evidence of disease progression. Stable osseous metastases.", "stable", []),
    ("Findings suspicious for progression.", None, []),
    ("Progression cannot be excluded.", None, []),
    ("Progression of disease is not seen.", None, []),
    ("No new liver lesions.", None, []),
    ("New lesions in the right lobe of the liver and stable bone lesions.", "stable", ["Liver"]),
    ("Partial response in the liver; new 1.2 cm pulmonary nodule.", "response", ["Lung"]),
    ("CT of 12 May 2024: progressive disease in bone.", "progression", []),
    ("New left axillary lymph node.", None, []),  # regional, not a distant site
    ("Stable disease but new brain metastases.", "stable", ["Brain"]),
    ("There is no interval change.", "stable", []),
    ("New liver and lung lesions are not seen.", None, []),
    ("New lytic lesion in the T8 vertebra.", None, ["Bone"]),
    ("New hypodense lesion in segment 6 of the liver.", None, ["Liver"]),
    ("No new lytic lesions.", None, []),
])
def test_the_imaging_rule_reads_only_what_a_clause_states(text, status, sites):
    r = imaging_read(text)
    assert (r["status"], r["new_sites"]) == (status, sites)


def test_the_imaging_rule_says_which_clauses_it_set_aside_and_why():
    r = imaging_read("No evidence of progression. Possible new hepatic lesions. Stable bones.")
    assert r["status"] == "stable"
    assert [a["why"] for a in r["set_aside"]] == ["negated: progression",
                                                  "hedged: new hepatic lesions"]


def test_negated_and_hedged_sentences_state_nothing():
    text = ("Synthetic example. No evidence of progression. Possible new lesion in the liver. "
            "Stable disease.")
    read = imaging_report.read(text.encode(), date="2026-03-01").entries[0].details["read"]
    assert read["status"] == "stable" and read["new_sites"] == [] and len(read["set_aside"]) == 2


@pytest.mark.parametrize("text", [
    "Possible " + "progression and new hepatic lesions " * 1000,   # a 35,000-character clause
    "New lesion in " + "a" * 400 + " liver",
    "New" + " " * 800 + "x",
])
def test_crafted_text_returns_quickly(text):
    start = time.perf_counter()
    imaging_read(text)
    assert time.perf_counter() - start < 1.0


def test_a_report_is_one_imaging_entry():
    r = imaging_report.read(imaging_report.ADAPTER.example, filename="ct.txt", date="2026-03-01",
                            title="CT chest, abdomen and pelvis")
    e = r.entries[0]
    assert (e.kind, e.workbench, e.name, e.date) == (
        "imaging", "imaging", "CT chest, abdomen and pelvis", "2026-03-01")
    d = e.details
    assert d["read"]["status"] == "progression" and d["read"]["new_sites"] == ["Liver"]
    assert (d["modality"], d["body_part"], d["header"], d["attachment"]) == (None, None, None, None)
    assert d["description"] == "CT chest, abdomen and pelvis" and d["text"].startswith("Synthetic")
    assert e.result == "read as progression; new liver named"
    plain = imaging_report.read(b"Unremarkable study.").entries[0]
    assert (plain.name, plain.result, plain.details["read"]["status"]) == (
        "Imaging report", "no overall read stated", None)


def test_a_bad_date_or_a_scanned_report_is_refused():
    assert "not a date" in imaging_report.read(b"Stable.", date="soon").rejected[0].reason
    from pypdf import PdfWriter

    w, out = PdfWriter(), io.BytesIO()
    w.add_blank_page(612, 792)
    w.write(out)
    r = imaging_report.read(out.getvalue(), filename="ct.pdf")
    assert r.entries == [] and "no text layer" in r.rejected[0].reason
