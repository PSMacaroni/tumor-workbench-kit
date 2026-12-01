"""The evolution page draws (streamlit.testing AppTest): the script calls the view's ``render``,
so the page is tested before the workbench is listed in ``WORKBENCHES``."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from app.views import evolution as evo_view  # noqa: E402
from tests.test_app import shown  # noqa: E402
from tests.test_workbench_evolution import ADVICE, every_row, make, rx, seq  # noqa: E402
from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app.views import evolution
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
evolution.render(store.load(os.environ["EVO_PATIENT"]), store)
"""


def run(tmp_path, monkeypatch, file):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    monkeypatch.setenv("EVO_PATIENT", file.id)
    Store(tmp_path).save(file)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def text(at) -> str:
    return shown(at).replace("\\", "")


def test_the_page_of_a_file_that_raises_every_row(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, every_row())
    assert not at.exception and not at.error
    page = text(at)
    for said in ("Look here first", "Hypotheses from the literature", "What would count as "
                 "seeing it in the record", "for clinician review", "Clonal order",
                 "Across samples", "Rules this view applies", "Blood is not only tumor",
                 "hypothesis", "Schiavon et al. 2015", "PMID 26560360",
                 "watch list", "not this patient's probability"):
        assert said in page, said
    assert "trust: " in page  # the alerts are drawn
    assert not ADVICE.search(page), ADVICE.search(page)


def test_the_clonal_order_and_cell_fractions_are_drawn_as_inferences(tmp_path, monkeypatch):
    cn = [{"gene": "PIK3CA", "copies": 2.0, "call": 0}, {"gene": "TP53", "copies": 2.0,
                                                          "call": 0}]
    f = make(seq("2025-02-01", ("PIK3CA", "p.H1047R", 250, 1000), ("TP53", "p.R175H", 60, 1000),
                 copy_number=cn, purity=0.6),
             seq("2025-09-01", ("PIK3CA", "p.H1047R", 300, 1000), sample="S2", purity=0.7),
             biomarkers={"ER": "positive"})
    page = text(run(tmp_path, monkeypatch, f))
    assert "computed" in page and "Linear, by cell fraction" in page
    assert "model inference" in page and "copies at the gene not stated" in page


def test_another_cancer_says_why_it_has_no_hypothesis(tmp_path, monkeypatch):
    f = make(rx("letrozole", "2025-01-10"), cancer="colorectal")
    at = run(tmp_path, monkeypatch, f)
    assert not at.exception
    assert "breast cancer only" in at.info[0].value and "colorectal" in at.info[0].value
    assert "No alert is raised here." in text(at)


def test_an_observation_without_an_alert_is_a_line_for_review(tmp_path, monkeypatch):
    f = make(rx("letrozole", "2025-01-10"), seq("2025-06-01", ("ESR1", "p.P222S", 50, 200)),
             biomarkers={"ER": "positive"})
    page = text(run(tmp_path, monkeypatch, f))
    assert "a change in the gene: ESR1 p.P222S" in page
    assert evo_view.REVIEW_HEAD in page and evo_view.NOT_ALERTED in page
    assert "No alert is raised here." not in page  # never above a line that needs review
