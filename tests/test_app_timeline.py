"""The timeline's comparison of two versions, through the shell (streamlit.testing AppTest): the
summary line, changed words, alerts reworded, workbench summaries, and the cases with nothing to
compare."""

import pytest

pytest.importorskip("streamlit")

from tests.test_app import run, shown  # noqa: E402
from tests.test_compare import alert, card, stand_ins  # noqa: E402
from tests.test_timeline import NOW, ca153  # noqa: E402
from tumorkit.model import OBSERVED, Finding, add_version, new_file  # noqa: E402
from tumorkit.store import Store  # noqa: E402


def local(tmp_path, versions):
    """A local file P-0001 with one CA 15-3 value per version after the first."""
    f = new_file("P-0001", "Patient seen in clinic", "breast", now=NOW)
    for month, v in enumerate(versions, start=1):
        f = add_version(f, [ca153(month, v)], f"lab {month}", now=NOW)
    Store(tmp_path).save(f)


@pytest.mark.parametrize("patient", ["SYN-BREAST-001", "SYN-CRC-001"])
def test_the_comparison_draws_for_both_synthetic_patients(tmp_path, monkeypatch, patient):
    at = run(tmp_path, monkeypatch, patient=patient, view="timeline")
    assert not at.exception and not at.error
    text = shown(at)
    assert "Compare two versions" in text and "not a trend" in text
    assert any(line.startswith("**Version ") for line in text.splitlines())


def test_a_changed_finding_shows_its_changed_words(tmp_path, monkeypatch):
    run(tmp_path, monkeypatch)  # the first run writes the synthetic patients
    local(tmp_path, [28, 44])
    at = run(tmp_path, monkeypatch, patient="P-0001", view="timeline")
    assert not at.exception and not at.error
    text = shown(at)
    assert "Findings changed" in text and "<ins>" in text and "<del>" in text
    assert "Workbench summaries changed" in text and "1 entry added" in text


def test_alerts_reworded_raised_and_cleared(tmp_path, monkeypatch):
    run(tmp_path, monkeypatch)
    local(tmp_path, [28, 44])
    stand_ins(monkeypatch, findings={
        2: [Finding("k", "Grade 2 of 3.", OBSERVED)],
        3: [Finding("k", "No tumour seen in the margins today.", OBSERVED)]},
        alerts={2: [alert("Check the unit"), alert("Old", key="x:old")],
                3: [alert("Check the unit, mg/L"), alert("New", key="x:new")]},
        cards={2: [card("1 value")], 3: [card("2 values", 2)]})
    at = run(tmp_path, monkeypatch, patient="P-0001", view="timeline")
    assert not at.exception and not at.error
    text = shown(at)
    assert "Alerts reworded (still raised)" in text and "mg/L" in text
    assert "Alerts raised" in text and "Alerts cleared" in text
    assert "1 alert raised, 1 alert reworded, 1 alert cleared" in text
    assert "<br>" in text  # texts that share too little are shown whole


def test_one_version_or_the_same_version_twice_has_nothing_to_compare(tmp_path, monkeypatch):
    run(tmp_path, monkeypatch)
    Store(tmp_path).save(new_file("P-0001", "Patient seen in clinic", "breast", now=NOW))
    at = run(tmp_path, monkeypatch, patient="P-0001", view="timeline")
    assert not at.exception and "nothing to compare yet" in shown(at)
    local(tmp_path, [28])
    at = run(tmp_path, monkeypatch, patient="P-0001", view="timeline")
    at.selectbox(key="diff-a").select(2).run()
    assert not at.exception and "Choose two different versions." in shown(at)
