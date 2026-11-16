"""The outcomes page draws with no file open and with one open (streamlit.testing AppTest). The
shell does not route to it yet, so a short script calls its ``render`` directly."""

import json

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tests.test_app import said, shown  # noqa: E402
from tests.test_outcomes import NOW, cohort, event, lab, make  # noqa: E402
from tumorkit.model import add_version, from_offset, new_file  # noqa: E402
from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app.views import outcomes
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
patient = os.environ.get("OUTCOMES_PATIENT")
outcomes.render(store.load(patient) if patient else None, store)
"""


def run(tmp_path, monkeypatch, patient=None, files=None):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    if patient:
        monkeypatch.setenv("OUTCOMES_PATIENT", patient)
    else:
        monkeypatch.delenv("OUTCOMES_PATIENT", raising=False)
    store = Store(tmp_path)
    for f in cohort() if files is None else files:
        store.save(f)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def text(at) -> str:
    return shown(at).replace("\\", "")


def test_the_curves_by_a_field_with_the_risk_table_medians_and_the_test(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert not at.exception and not said(at.error)
    at.selectbox(key="outcomes-by").set_value("stage").run()
    assert not at.exception
    page = text(at)
    assert at.get("vega_lite_chart"), "the curves are drawn"
    assert "Overall survival by stage" in page and "Medians" in page
    assert "day 0" in page and "3 (0)" in page          # the risk table: 3 at risk, no events
    assert "Log-rank chi-square" in page and "describes synthetic data" in page
    assert "fewer than 10" in said(at.warning) and "placeholder" in page
    assert "Kaplan EL, Meier P" in page


def test_progression_free_survival_and_the_cancer_grouping(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert "Overall survival by cancer" in text(at)
    assert "one group or none" in text(at)                # every file is breast
    at.radio(key="outcomes-endpoint").set_value("pfs").run()
    assert not at.exception and "Progression-free survival by cancer" in text(at)


def test_a_grouping_known_after_the_origin_needs_a_landmark(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    at.selectbox(key="outcomes-by").set_value("responded").run()
    at.checkbox(key="outcomes-after").check().run()
    # a profile field cannot be read as at a landmark: no landmark is offered, the reason is
    assert "has no date in the patient's course" in said(at.warning)
    assert not at.get("vega_lite_chart") and not at.number_input
    at.selectbox(key="outcomes-by").set_value("cancer").run()   # a grouping function
    assert "immortal time bias" in said(at.warning) and not at.get("vega_lite_chart")
    assert "landmark_days" not in said(at.warning)
    at.number_input(key="outcomes-landmark").set_value(120).run()
    assert not at.exception and "immortal time bias" not in said(at.warning)
    assert "Landmark analysis" in text(at) and at.get("vega_lite_chart")


def test_an_endpoint_the_record_cannot_decide(tmp_path, monkeypatch):
    f = make("SYN-D1", [event("2024-01-10", "Dx", "diagnosis"), lab("2024-03-01"),
                        event(None, "Synthetic death, date not given", "death")])
    at = run(tmp_path, monkeypatch, patient="SYN-D1", files=[f])
    assert not at.exception
    assert "the death event e0003 has no date" in said(at.warning)
    assert "no numbers" in text(at) and "unclear" in text(at)
    at = run(tmp_path, monkeypatch, files=[f, *cohort()])
    assert "overall survival: the death event e0003 has no date" in text(at)


def test_files_left_out_say_why(tmp_path, monkeypatch):
    files = [*cohort(), make("LOC-1", [lab("2024-01-01")], kind="local")]
    at = run(tmp_path, monkeypatch, files=files)
    page = text(at)
    assert "Files left out" in page and "never mixed with public or local files" in page


def test_an_empty_store_and_an_unreadable_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, files=[])
    assert not at.exception and "No patient files yet" in text(at)
    (tmp_path / "BROKEN-1.json").write_text(json.dumps({"schema": 2}), encoding="utf-8")
    at = run(tmp_path, monkeypatch)
    assert not at.exception and "1 file cannot be read" in text(at)


def test_with_a_file_open_it_shows_its_endpoints_and_where_they_come_from(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-A0")
    assert not at.exception and not said(at.error)
    page = text(at)
    assert "Overall survival" in page and "Progression-free survival" in page
    assert "the diagnosis event" in page and "e0003" in page and "observed" in page
    assert "FDA" in page
    at.button(key="outcomes-across").click().run()
    assert at.query_params["view"] == "outcomes" and "patient" not in at.query_params


def test_a_file_without_endpoints_or_typed_events(tmp_path, monkeypatch):
    blank = new_file("SYN-X", "Synthetic patient, empty", "breast", kind="synthetic", now=NOW)
    rel = new_file("SYN-R", "Synthetic patient, relative dates", "breast", kind="synthetic",
                   dates="relative", now=NOW)
    rel = add_version(rel, [lab(from_offset(rel, 10)), event(from_offset(rel, 90), "Seen")],
                      "v", now=NOW)
    at = run(tmp_path, monkeypatch, patient="SYN-X", files=[blank, rel])
    assert not at.exception and "No endpoints for this file" in said(at.warning)
    at = run(tmp_path, monkeypatch, patient="SYN-R", files=[blank, rel])
    page = text(at)
    assert not at.exception and "records no event with a type" in page and "day 90" in page
