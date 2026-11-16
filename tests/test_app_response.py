"""The Response page through the shell (streamlit.testing AppTest). Until the lead adds
"response" to ``WORKBENCHES``, each test adds it here."""

import pytest

pytest.importorskip("streamlit")

from test_app import SYNTHETIC_CHIP, run, shown  # noqa: E402

from tumorkit import workbench  # noqa: E402
from tumorkit.intake import ingest, lesions_csv  # noqa: E402
from tumorkit.store import Store  # noqa: E402


@pytest.fixture(autouse=True)
def registered(monkeypatch):
    if "response" not in workbench.WORKBENCHES:
        monkeypatch.setattr(workbench, "WORKBENCHES", workbench.WORKBENCHES + ("response",))


def text(at) -> str:
    out = [shown(at)]
    for t in at.table:  # a wide table's to_string is cut short: read every cell
        out += [str(v) for row in t.value.itertuples(index=False) for v in row]
    return "\n".join(out).replace("\\", "")


def saved(tmp_path, cancer="breast"):
    store = Store(tmp_path)
    file = store.new("Synthetic lesions", cancer, kind="synthetic")
    file, _ = ingest(file, lesions_csv.read(lesions_csv.EXAMPLE, filename="lesions.csv"),
                     "lesions")
    store.save(file)
    return file.id


def test_the_page_shows_the_time_points_the_chart_the_lesions_and_the_rules(tmp_path,
                                                                            monkeypatch):
    patient = saved(tmp_path)
    at = run(tmp_path, monkeypatch, patient=patient, view="response")
    assert not at.exception and not at.error
    page = text(at)
    assert SYNTHETIC_CHIP in shown(at)
    for words in ("Time points", "Best overall response", "Change from the baseline",
                  "Lesions at each scan", "Checks against the criteria", "Sources",
                  "first scan (no treatment recorded)", "-35.0%", "+25.0%",
                  "computed from recorded measurements", "RECIST 1.1 (Eisenhauer et al., Eur J "
                  "Cancer 2009)", "placeholder", "mediastinal node",
                  "partial response on 2026-03-02 confirmed by partial response on 2026-04-27"):
        assert words in page, words
    assert "badge[PD]" in page
    assert len(at.get("vega_lite_chart")) == 1 and len(at.expander) == 4
    assert "Time point 2026-06-22: progressive disease" in page  # the alert, looked at first


def test_a_file_without_lesions_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="response")
    assert not at.exception and not at.error
    assert "No lesion measurements in this file" in text(at)


def test_a_lymphoma_file_says_the_criteria_do_not_cover_it(tmp_path, monkeypatch):
    patient = saved(tmp_path, cancer="lymphoma")
    at = run(tmp_path, monkeypatch, patient=patient, view="response")
    assert not at.exception and not at.error
    assert "not intended for lymphoma" in text(at)
