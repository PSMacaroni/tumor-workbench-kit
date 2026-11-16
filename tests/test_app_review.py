"""The review page draws marks on a synthetic patient and the ledger page (streamlit AppTest).

The shell does not route ``view=review`` yet, so the page is run on its own."""

from __future__ import annotations

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tumorkit import synthetic, timeline  # noqa: E402
from tumorkit.review import Ledger  # noqa: E402
from tumorkit.store import Store  # noqa: E402

PATIENT = "SYN-BREAST-001"


def _page(patient):
    import os

    from app.views import review as view
    from tumorkit.store import Store

    store = Store(os.environ["TUMORKIT_HOME"])
    view.render(store.load(patient) if patient else None, store)


def run(tmp_path, monkeypatch, patient=None):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    synthetic.write(Store(tmp_path))
    return AppTest.from_function(_page, args=(patient,), default_timeout=60).run()


def shown(at) -> str:
    return "\n".join(str(e.value) for e in at.main.get("markdown") + at.main.get("caption"))


def test_marking_a_finding_shows_the_mark_after_a_rerun(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, PATIENT)
    assert not at.exception
    finding = timeline.all_findings(Store(tmp_path).load(PATIENT))[0]
    key = f"review-finding-{finding.key}"
    note = 'Checked\nagainst "the report" <b>*bold*</b> # done'
    at.text_area(key=f"{key}-note").input(note)
    at.button(key=f"{key}-disagree").click().run()
    assert not at.exception
    (stored,) = Ledger(tmp_path).marks(PATIENT)
    assert (stored.key, stored.verdict, stored.note, stored.by) == (
        finding.key, "disagree", note, "reader")
    assert stored.version == len(Store(tmp_path).load(PATIENT).versions)
    from app import ui

    (line,) = [c.value for c in at.main.get("caption") if c.value.startswith("Latest mark:")]
    assert line.startswith("Latest mark: **disagree** by reader at `")
    assert line.endswith(f"on version {stored.version}  \nNote: {ui.esc(note)}")  # escaped
    assert r"\<b\>\*bold\*\</b\> \# done" in line
    assert at.text_area(key=f"{key}-note").value == ""
    assert Store(tmp_path).problems() == {}  # the patient file is unchanged and readable


def test_a_shared_key_says_where_the_mark_was_made_and_repeats_are_skipped(tmp_path, monkeypatch):
    """A small workbench in place of labs: a finding given twice, an alert with the finding's
    key and an empty ``opens``."""
    import dataclasses

    from tumorkit import workbench
    from tumorkit.model import OBSERVED, Alert, Finding

    def findings(file):
        return [Finding("fake:same", "Stated twice", OBSERVED, "labs")] * 2

    def alerts(file):
        return [Alert("Raised on the same thing", OBSERVED, "fake rule", key="fake:same",
                      opens=())]

    monkeypatch.setitem(workbench.REGISTRY, "labs", dataclasses.replace(
        workbench.load_all()["labs"], findings=findings, alerts=alerts))
    at = run(tmp_path, monkeypatch, PATIENT)
    assert not at.exception
    assert len([b for b in at.main.get("button") if b.key == "review-finding-fake:same-agree"]) == 1
    at.button(key="review-alert-fake:same-unsure").click().run()
    assert not at.exception
    lines = [c.value for c in at.main.get("caption") if c.value.startswith("Latest mark")]
    assert any(t.startswith("Latest mark on the alert: **unsure**") for t in lines)
    assert any(t.startswith("Latest mark: **unsure**") for t in lines)
    (stored,) = Ledger(tmp_path).marks(PATIENT)
    assert (stored.what, stored.workbench) == ("alert", "")


def test_the_ledger_page_shows_the_summary_and_the_latest_marks(tmp_path, monkeypatch):
    empty = run(tmp_path, monkeypatch)
    assert not empty.exception and "No marks yet" in shown(empty)
    at = run(tmp_path, monkeypatch, PATIENT)
    finding = timeline.all_findings(Store(tmp_path).load(PATIENT))[0]
    at.button(key=f"review-finding-{finding.key}-agree").click().run()
    ledger = run(tmp_path, monkeypatch)
    assert not ledger.exception
    text = shown(ledger) + "\n".join(t.value.to_string() for t in ledger.main.get("table"))
    assert "Where readers disagree" in text and "too few to read" in text
    assert PATIENT in text and "agree" in text
    assert "-badge[Synthetic]" in text and "placeholder" in text  # labels, and the cut-off's
