"""The omics page draws (streamlit.testing AppTest): the script calls the view's ``render``."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from app.views import omics as omics_view  # noqa: E402
from tests.test_app import shown  # noqa: E402
from tests.test_workbench_omics import REF, make, om  # noqa: E402
from tumorkit.intake import omics_table  # noqa: E402
from tumorkit.store import Store  # noqa: E402
from tumorkit.synthetic import EXAMPLES  # noqa: E402
from tumorkit.workbench import omics_sets  # noqa: E402

SCRIPT = """
import os
from app.views import omics
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
omics.render(store.load(os.environ["OMICS_PATIENT"]), store)
"""


def run(tmp_path, monkeypatch, file):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    monkeypatch.setenv("OMICS_PATIENT", file.id)
    Store(tmp_path).save(file)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def text(at) -> str:
    return shown(at).replace("\\", "")


def example(name: str):
    data = (EXAMPLES / "breast" / name).read_bytes()
    return omics_table.read(data, filename=name, date="2026-02-01").entries


def test_the_example_layers_markers_immune_and_search(tmp_path, monkeypatch):
    f = make(*example("rna_1.tsv"), *example("protein_1.tsv"),
             om("methylation", "beta", {"ESR1": 0.12, "BRCA1": 0.41}),
             biomarkers={"ER": "positive", "PR": "positive", "HER2": "negative"})
    at = run(tmp_path, monkeypatch, f)
    assert not at.exception and not at.error
    page = text(at)
    for said in ("Layers", "GDC STAR gene counts", "GDC RPPA", "none stated",
                 "ER recorded positive in the profile", "no reference cohort is stated",
                 "ER-alpha protein", "BRCA1 methylated", "Cytolytic activity",
                 "Rooney MS et al.", "No gene sets supplied", "No subtype centroids supplied",
                 "placeholder", "model inference", "observed"):
        assert said in page, said
    assert "recommend" not in page.lower()
    at.text_input(key="omics-search").set_value("GATA3").run()
    assert not at.exception and "GATA3 88.6 (RNA, tpm" in text(at)
    at.text_input(key="omics-search").set_value("KRAS").run()
    assert "is not in this file's omics layers" in text(at)


def test_a_disagreement_is_a_line_for_clinician_review_not_an_alert(tmp_path, monkeypatch):
    f = make(om("rna", "z-score", {"ESR1": -2.1}, reference=REF),
             om("methylation", "beta", {"ESR1": 0.6}), biomarkers={"ER": "positive"})
    at = run(tmp_path, monkeypatch, f)
    page = text(at)
    assert not at.exception and "they disagree, for clinician review" in page
    assert "trust: weak" not in page  # a line for review, not an alert
    assert "Nothing here needs attention." not in page  # never above a line that needs review
    assert omics_view.NOT_ALERTED in page and omics_view.REVIEW_HEAD in page
    head = page.index(omics_view.REVIEW_HEAD)
    assert head < page.index("ER recorded positive", head) < page.index("Layers")
    assert "methylated · placeholder cutoff" in page  # the call's chip, not only the line
    assert ":orange-badge[disagree]" in shown(at)  # coloured like the other placeholder calls


def test_nothing_to_review_keeps_the_default_words(tmp_path, monkeypatch):
    f = make(om("rna", "z-score", {"ESR1": 2.1}, reference=REF), biomarkers={"ER": "positive"})
    page = text(run(tmp_path, monkeypatch, f))
    assert "Nothing here needs attention." in page and omics_view.REVIEW_HEAD not in page


def test_a_stated_reference_on_tpm_and_no_rna_for_the_sets(tmp_path, monkeypatch):
    monkeypatch.setitem(omics_sets.SETS, "general", {"Synthetic set": {"genes": ("A",)}})
    f = make(om("protein", "log2", {"A": 1.0}, reference=REF), cancer="a_b*c")
    at = run(tmp_path, monkeypatch, f)
    page = text(at)
    assert "is stated, but the values are on the log2 scale, so no cutoff is applied" in page
    assert "this file has none" in page and "No gene sets supplied" not in page
    assert r"No marker data for a\_b\*c cancer" in shown(at)  # escaped Markdown


def test_a_file_without_omics(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make(biomarkers={"ER": "positive"}))
    assert not at.exception and "No omics in this file" in at.info[0].value
