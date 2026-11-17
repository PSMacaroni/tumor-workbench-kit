"""The ctDNA page through the shell (streamlit.testing AppTest). Until the lead adds "ctdna" to
``WORKBENCHES``, each test adds it here."""

import pytest

pytest.importorskip("streamlit")

from test_app import SYNTHETIC_CHIP, run, shown  # noqa: E402

from tumorkit import workbench  # noqa: E402
from tumorkit.intake import ctdna_csv, ingest  # noqa: E402
from tumorkit.model import Entry, add_version  # noqa: E402
from tumorkit.store import Store  # noqa: E402


@pytest.fixture(autouse=True)
def registered(monkeypatch):
    if "ctdna" not in workbench.WORKBENCHES:
        monkeypatch.setattr(workbench, "WORKBENCHES", workbench.WORKBENCHES + ("ctdna",))


def text(at) -> str:
    out = [shown(at)]
    for t in at.table:  # a wide table's to_string is cut short: read every cell
        out += [str(v) for row in t.value.itertuples(index=False) for v in row]
    return "\n".join(out).replace("\\", "")


def saved(tmp_path, cancer="breast"):
    store = Store(tmp_path)
    file = store.new("Synthetic plasma", cancer, kind="synthetic")
    file = add_version(file, [
        Entry(kind="treatment", name="Letrozole", date="2025-01-01", end_date="2026-03-09",
              details={"intent": "adjuvant"}),
        Entry(kind="treatment", name="Fulvestrant with palbociclib", date="2026-03-17")], "tx")
    file, _ = ingest(file, ctdna_csv.read(ctdna_csv.EXAMPLE, filename="ctdna.csv"), "ctDNA")
    store.save(file)
    return file.id


def test_the_page_shows_the_calls_the_response_the_origins_and_the_trial(tmp_path, monkeypatch):
    patient = saved(tmp_path)
    at = run(tmp_path, monkeypatch, patient=patient, view="ctdna")
    assert not at.exception and not at.error
    page = text(at)
    assert SYNTHETIC_CHIP in shown(at)
    for words in ("Allele fraction across draws", "Calls draw by draw",
                  "Molecular response (ctDNA)", "Not the RECIST response",
                  "no consensus definition", "MR50", "MR90", "MR100",
                  "Where each variant may come from", "possible clonal hematopoiesis",
                  "What a published trial studied", "PADA-1", "SERENA-6",
                  "What ctDNA cannot see", "not detected (<0.1%)", "2.1%", "-62%",
                  "placeholder", "Sources"):
        assert words in page, words
    assert len(at.get("vega_lite_chart")) == 1
    lowered = page.lower().replace("never a recommendation", "")  # what ctDNA cannot see
    for bad in ("switch", "recommend", "should", "consider", "candidate", "eligible", "benefit"):
        assert bad not in lowered, bad
    for words in ("not matched: no CDK4/6 inhibitor recorded with it",
                  "randomised to fulvestrant with palbociclib", "in this one record",
                  "would be needed to settle it", "clearance of"):
        assert words in page, words


def test_a_file_without_plasma_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="ctdna")
    assert not at.exception and not at.error
    assert "No plasma (ctDNA) sample in this file" in text(at)


def test_another_cancer_shows_no_trial_section(tmp_path, monkeypatch):
    patient = saved(tmp_path, cancer="lung")
    at = run(tmp_path, monkeypatch, patient=patient, view="ctdna")
    assert not at.exception and not at.error
    page = text(at)
    assert "What a published trial studied" not in page and "Molecular response" in page
