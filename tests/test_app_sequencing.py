"""The sequencing page (streamlit.testing AppTest): the synthetic breast patient as it is, and
with a later tissue sample (variants_3.vcf), its segments (copy_number_1.seg), a gene-level
copy-number table and evidence entries added."""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from app import ui  # noqa: E402
from tumorkit import intake, synthetic  # noqa: E402
from tumorkit.intake import copy_number, variants  # noqa: E402
from tumorkit.model import Entry  # noqa: E402
from tumorkit.store import Store  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[1] / "tumorkit" / "examples" / "breast"
GENES = (b"Hugo_Symbol\tSYN-BREAST-001-T3\nERBB2\t0\nCCND1\t2\nCDKN2A\t-2\nPTEN\t-1\n"
         b"MYC\t1\n")


def run(tmp_path, monkeypatch, patient="SYN-BREAST-001"):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    at = AppTest.from_file("../app/streamlit_app.py", default_timeout=60)
    at.query_params["patient"] = patient
    at.query_params["view"] = "sequencing"
    return at.run()


def text(at) -> str:
    out = []

    def walk(node):
        for attr in ("value", "label"):
            try:
                v = getattr(node, attr, None)
            except Exception:  # noqa: BLE001  an element without that field
                continue
            if v is not None:
                out.append(v.to_string() if hasattr(v, "to_string") else str(v))
        for child in getattr(node, "children", {}).values():
            walk(child)

    walk(at.main)
    for t in at.table:  # a wide table's to_string is cut short: read every cell
        out += [str(v) for row in t.value.itertuples(index=False) for v in row]
        out += [str(c) for c in t.value.columns]
    return "\n".join(out).replace("\\", "")


def deeper(tmp_path) -> None:
    store = Store(tmp_path)
    synthetic.write(store)
    f = store.load("SYN-BREAST-001")
    vcf = variants.read((EXAMPLES / "variants_3.vcf").read_bytes(), filename="variants_3.vcf",
                        file=f, date="2026-05-02", sample_type="tissue", site="liver",
                        territory_mb=1.2)
    seg = copy_number.read((EXAMPLES / "copy_number_1.seg").read_bytes(), file=f,
                           filename="copy_number_1.seg", date="2026-05-02", purity=0.6,
                           ploidy=2.0, sample_type="tissue")
    genes = copy_number.read(GENES, file=f, date="2026-05-03", sample_type="tissue")
    civic = Entry(kind="evidence", name="CIViC EID1", workbench="evidence", details={
        "source": "civic", "ref": "EID1", "statement": "synthetic item", "level": "B",
        "significance": "resistance", "citation": "Synthetic 2020",
        "about": {"gene": "ESR1", "change": "p.D538G", "cancer": "breast"}})
    for result in (vcf, seg, genes, intake.Result(entries=[civic])):
        assert result.entries, result.rejected
        f, _ = intake.ingest(f, result, "added for the test")
    store.save(f)


def test_the_synthetic_breast_page_draws(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    shown = text(at)
    for heading in ("Variants", "Across samples", "Evidence for one variant", "What to watch",
                    "Allele fractions and the clonal range", "Mutation burden", "Pathways",
                    "Samples"):
        assert heading in shown, heading
    assert "PADA-1" in shown  # letrozole is recorded
    heads = [str(c) for t in at.table for c in t.value.columns]
    # st.table reads a header as Markdown: escaped, it shows the name as written
    assert ui.esc("SYN-BREAST-001-T1 · 2024-03-20 · not stated") in heads
    assert "every record in the file; it has no filter column" in shown  # the MAFs have none


def test_a_deeper_file_shows_copy_number_the_grid_and_the_ladder(tmp_path, monkeypatch):
    deeper(tmp_path)
    at = run(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    shown = text(at)
    assert "Copy number" in shown and "deep deletion" in shown and "GRCh38" in shown
    assert "not detected" in shown or "detected" in shown
    assert "ESR1 p.D538G" in shown and "liver" in shown
    assert "60% (copy-number entry" in shown and "Segments give no copies" in shown
    at.selectbox(key="seq-ladder").select("ESR1 p.D538G").run()
    assert not at.exception and "EID1" in text(at)
    at.selectbox(key="seq-cn").select_index(0).run()
    assert not at.exception and len(at.get("vega_lite_chart")) >= 2  # fractions and segments
    at.text_input(key="seq-search").input("deleted").run()
    assert not at.exception and "CDKN2A: deep deletion" in text(at)


def test_tied_copy_number_tests_are_all_shown_on_the_page(tmp_path, monkeypatch):
    deeper(tmp_path)
    store = Store(tmp_path)
    f = store.load("SYN-BREAST-001")
    again = copy_number.read(b"Hugo_Symbol\tSYN-BREAST-001-T3\nERBB2\t2\nCCND1\t2\n", file=f,
                             date="2026-05-03", sample_type="tissue")  # a second table that day
    f, _ = intake.ingest(f, again, "added for the test")
    store.save(f)
    at = run(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    shown = text(at)
    assert "No single copy-number result" in shown  # ERBB2: neutral in one test, amplified in one
    assert "amplification on 2026-05-03; the tests differ and none is picked" in shown
    assert "CCND1 (amplification, the same in 2 tests on 2026-05-03" in shown
    assert "ERBB2 amplification in a tie" in shown  # the alert is still raised
    at.text_input(key="seq-search").input("amplified").run()
    lines = text(at)
    assert not at.exception and "CCND1: amplification, the same in 2 tests" in lines
    assert "ERBB2: " in lines and "no gene is amplified" not in lines


def test_the_colorectal_page_and_an_empty_search(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, "SYN-CRC-001")
    assert not at.exception and not at.error
    assert "no pathway grouping with a source for colorectal" in text(at)
    at.text_input(key="seq-search").input("lymphocytes").run()
    assert not at.exception
