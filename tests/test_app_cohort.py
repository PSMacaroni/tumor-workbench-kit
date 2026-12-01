"""The cohort page draws with no file open and with one open (streamlit.testing AppTest). The
shell does not route to it yet, so a two-line script calls its ``render`` directly."""

import json

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tests.test_app import said, shown  # noqa: E402
from tests.test_cohort import NOW, lab, make, six  # noqa: E402
from tumorkit.model import add_version, from_offset, new_file  # noqa: E402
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


def test_a_relative_file_shows_its_last_entry_as_a_day(tmp_path, monkeypatch):
    rel = new_file("SYN-R", "Synthetic patient, relative dates", "breast", kind="synthetic",
                   dates="relative", now=NOW)
    rel = add_version(rel, [lab(from_offset(rel, 120), 20)], "v", now=NOW)
    at = run(tmp_path, monkeypatch, files=[*six(), rel])
    df = table(at)
    assert df.set_index("ID").loc["SYN-R", "Last entry"] == "day 120"
    assert df.set_index("ID").loc["SYN-A", "Last entry"] == "2026-02-01"


def test_open_alerts_is_a_number_column(tmp_path, monkeypatch):
    df = table(run(tmp_path, monkeypatch))
    assert str(df["Open alerts"].dtype) == "Int64"
    assert list(df["Open alerts"]) == [0, 1, 1, 0, 0, 1]


def test_files_a_workbench_cannot_read_stay_listed_under_any_filter(tmp_path, monkeypatch):
    from tests.test_cohort import _breaking_labs

    _breaking_labs(monkeypatch)
    at = run(tmp_path, monkeypatch)
    assert not at.exception
    assert "A workbench cannot read" in shown(at)
    assert table(at)["Open alerts"].isna().all()
    at.checkbox(key="cohort-alerts").check().run()
    assert not at.exception
    text = shown(at)
    assert "No file matches these filters" in text and "Files a workbench cannot read" in text
    assert "cannot check" in text and "SYN-F" in text


@pytest.mark.parametrize("n, more", [(50, False), (51, True)])
def test_the_page_says_when_there_are_more_hits_than_it_shows(tmp_path, monkeypatch, n, more):
    files = [make(f"SYN-{i:03d}", "breast", "I", [lab("2026-01-01", 20)]) for i in range(n)]
    at = run(tmp_path, monkeypatch, files=files)
    at.text_input(key="cohort-search").input("ca 15-3").run()
    assert not at.exception
    assert sum(b.key.startswith("cohort-hit-") for b in at.button) == 50
    assert ("the first 50 are shown" in shown(at)) is more


def test_with_a_file_open_it_shows_the_files_like_it_and_where_it_sits(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-A")
    assert not at.exception and not said(at.error)
    text = shown(at).replace("\\", "")
    assert "Patients like this one" in text and "Where this patient sits" in text
    assert "SYN-B" in text and "placeholder" in text and "-badge[Synthetic]" in text
    colorectal = shown(run(tmp_path, monkeypatch, patient="SYN-F")).replace("\\", "")
    assert "1 synthetic file of colorectal cancer holds CEA" in colorectal
