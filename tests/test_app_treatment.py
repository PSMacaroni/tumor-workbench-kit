"""The treatment page draws (streamlit.testing AppTest). The shell does not route to it until
``treatment`` is in ``WORKBENCHES``, so a short script calls its ``render`` directly."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tests.test_app import shown  # noqa: E402
from tests.test_workbench_treatment import day, event, make, tx  # noqa: E402
from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app.views import treatment
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
treatment.render(store.load(os.environ["TREATMENT_PATIENT"]), store)
"""


def run(tmp_path, monkeypatch, file):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    monkeypatch.setenv("TREATMENT_PATIENT", file.id)
    Store(tmp_path).save(file)
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def text(at) -> str:
    return shown(at).replace("\\", "")


@pytest.mark.parametrize("dates", ["calendar", "relative"])
def test_the_swimmer_the_lines_the_durations_and_the_rules(tmp_path, monkeypatch, dates):
    f = make(tx("Carboplatin + Paclitaxel", 0, 90, line=1, stopped_for="progression"),
             tx("Docetaxel", 120), tx("Unknown course", None),
             event(85, "Scan shows growth", type="progression"), dates=dates)
    at = run(tmp_path, monkeypatch, f)
    assert not at.exception and not at.error
    page = text(at)
    assert at.get("vega_lite_chart"), "the swimmer chart is drawn"
    for said in ("Lines of therapy", "Time on treatment", "stated in the record",
                 "reconstructed by default rule (placeholder)", "carboplatin, paclitaxel",
                 "progression", "not placed in a line", "Meng W et al.", "not validated",
                 "(no stop date recorded)", "another published rule can draw it otherwise",
                 "the response workbench's own"):
        assert said in page, said
    assert "recommend" not in page.lower()


def test_a_file_without_treatment(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make(event(0, "Seen in clinic")))
    assert not at.exception and "No treatment in this file" in at.info[0].value
    assert not at.get("vega_lite_chart")


def test_a_line_without_a_start_date_draws_no_bar(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make(tx("A", None, line=1)))
    assert not at.exception and "No line has a start date to draw" in text(at)


def test_a_file_whose_only_course_is_given_alongside_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, make(tx("Denosumab", 0)))
    page = text(at)
    assert not at.exception and "No line of therapy to draw" in page
    assert "No line has a start date" not in page and "counted as given alongside" in page


def test_the_bar_tooltip_keeps_the_stop_apart_from_where_the_bar_is_drawn(monkeypatch):
    from app.views import treatment as view
    from tumorkit.workbench import treatment

    charts = []
    monkeypatch.setattr(view.st, "altair_chart", lambda c, **k: charts.append(c.to_dict()))
    monkeypatch.setattr(view.st, "caption", lambda *a, **k: None)
    f = make(tx("A", 0, 90, stopped_for="toxicity"), tx("B", 120),
             event(200, "Seen", type="last contact"))
    view._chart(f, treatment.swimmer(f))
    [spec] = charts
    bar = spec["layer"][0]
    rows = spec["datasets"][bar["data"]["name"]]
    assert [(x["label"], x["stop"], x["drawn_to"], x["stopped"]) for x in rows] == [
        ("Line 1", day(90), day(90), "toxicity"),
        ("Line 2", "no stop date recorded", f"{day(200)}, the file's last dated entry", "")]
    titles = {t.get("title") for t in bar["encoding"]["tooltip"]}
    assert {"stop", "bar drawn to", "stopped for"} <= titles
    assert not any("ongoing" in x[k] for x in rows for k in ("stop", "drawn_to", "stopped"))
