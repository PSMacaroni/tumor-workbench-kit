"""The omics page draws (streamlit.testing AppTest). ``omics`` is not in ``WORKBENCHES`` until
the lead adds it, so the script appends it before calling the view's ``render``."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tests.test_app import shown  # noqa: E402
from tests.test_workbench_omics import REF, make, om  # noqa: E402
from tumorkit.intake import omics_table  # noqa: E402
from tumorkit.store import Store  # noqa: E402
from tumorkit.synthetic import EXAMPLES  # noqa: E402

SCRIPT = """
import os
import tumorkit.workbench as w
w.WORKBENCHES = (*w.WORKBENCHES, "omics")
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


def test_a_disagreement_is_looked_at_first(tmp_path, monkeypatch):
    f = make(om("rna", "z-score", {"ESR1": -2.1}, reference=REF), biomarkers={"ER": "positive"})
    at = run(tmp_path, monkeypatch, f)
    assert not at.exception and "they disagree, worth a second look" in text(at)
    assert "trust: weak" in text(at)


def test_a_file_without_omics(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make(biomarkers={"ER": "positive"}))
    assert not at.exception and "No omics in this file" in at.info[0].value
