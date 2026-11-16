"""The cohort page draws with no file open and with one open (streamlit.testing AppTest). The
shell does not route to it yet, so a two-line script calls its ``render`` directly."""

import json

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tests.test_app import said, shown  # noqa: E402
from tests.test_cohort import six  # noqa: E402
from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app.views import cohort
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
patient = os.environ.get("COHORT_PATIENT")
cohort.render(store.load(patient) if patient else None, store)
"""


def run(tmp_path, monkeypatch, patient=None, files=None):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    if patient:
        monkeypatch.setenv("COHORT_PATIENT", patient)
    else:
        monkeypatch.delenv("COHORT_PATIENT", raising=False)
    store = Store(tmp_path)
    for f in six() if files is None else files:
        store.save(f)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def table(at):
    return at.dataframe[0].value


def test_the_cohort_page_shows_the_strip_and_every_file_marked(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert not at.exception
    text = shown(at)
    assert "Files" in text and "With open alerts" in text
    df = table(at)
    assert list(df["ID"]) == [f"SYN-{c}" for c in "ABCDEF"]
    assert set(df["Kind"]) == {"Synthetic"}
    assert "CA 15-3 high" in set(df["Lab flags"])


def test_the_filters_narrow_the_table(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    at.multiselect(key="cohort-cancer").set_value(["colorectal"]).run()
    assert list(table(at)["ID"]) == ["SYN-F"]
    at.multiselect(key="cohort-cancer").set_value([]).run()
    at.multiselect(key="cohort-stage").set_value(["II"]).run()
    assert list(table(at)["ID"]) == ["SYN-A", "SYN-B", "SYN-D"]
    at.multiselect(key="cohort-stage").set_value([]).run()
    at.checkbox(key="cohort-alerts").check().run()
    assert list(table(at)["ID"]) == ["SYN-B", "SYN-C", "SYN-F"]
    assert not at.exception


def test_a_search_result_opens_its_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    at.text_input(key="cohort-search").input("bone").run()
    assert not at.exception
    assert "SYN-C" in shown(at) and "-badge[Synthetic]" in shown(at)
    at.button(key="cohort-hit-0").click().run()
    assert at.query_params["patient"] == "SYN-C" and at.query_params["view"] == "imaging"


@pytest.mark.parametrize("query", ["nothing has this", "x" * 10_000, "[(*"])
def test_a_search_with_no_result_says_so(tmp_path, monkeypatch, query):
    at = run(tmp_path, monkeypatch)
    at.text_input(key="cohort-search").input(query).run()
    assert not at.exception
    assert not any(b.key.startswith("cohort-hit-") for b in at.button)


def test_an_empty_store_and_an_unreadable_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, files=[])
    assert not at.exception and "No patient files yet" in shown(at)
    (tmp_path / "BROKEN-1.json").write_text(json.dumps({"schema": 2}), encoding="utf-8")
    at = run(tmp_path, monkeypatch)
    assert not at.exception
    assert "1 file cannot be read" in shown(at) and len(table(at)) == 6


def test_with_a_file_open_it_shows_the_files_like_it_and_where_it_sits(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-A")
    assert not at.exception and not said(at.error)
    text = shown(at).replace("\\", "")
    assert "Patients like this one" in text and "Where this patient sits" in text
    assert "SYN-B" in text and "placeholder" in text and "-badge[Synthetic]" in text
    colorectal = shown(run(tmp_path, monkeypatch, patient="SYN-F")).replace("\\", "")
    assert "1 synthetic file of colorectal cancer holds CEA" in colorectal
