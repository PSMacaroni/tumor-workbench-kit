"""The patient list as a worklist, through the shell (streamlit.testing AppTest): its columns,
filters given in the address and kept across reruns and a visit to a file, hostile address
values, the cache that keeps a filter change from running any workbench, review marks and what
changed since a file was opened."""

import dataclasses

import pytest

pytest.importorskip("streamlit")

from tests.test_app import run, shown  # noqa: E402
from tumorkit.model import now  # noqa: E402
from tumorkit.review import Ledger, Mark  # noqa: E402

BOTH = ["SYN-BREAST-001", "SYN-CRC-001"]


def table(at):
    return at.dataframe[0].value


def ids(at):
    return list(table(at)["ID"])


def address(at, name):
    """An address parameter as text, or None ("" or a missing key)."""
    v = at.query_params.get(name)
    v = v[-1] if isinstance(v, list) and v else v
    return v or None


def test_every_row_says_what_it_holds_and_is_marked_synthetic(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    df = table(at)
    assert sorted(df["ID"]) == BOTH and set(df["Kind"]) == {"Synthetic"}
    assert {"Holds", "Open alerts", "Top open alert", "Last change",
            "Changed since you opened it"} <= set(df.columns)
    assert "Labs" in df.set_index("ID").loc["SYN-BREAST-001", "Holds"]
    assert [b.key for b in at.button if b.key == "import-study"]


def test_a_filter_given_in_the_address_is_applied_and_survives_a_rerun(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, q="crc")
    assert not at.exception and ids(at) == ["SYN-CRC-001"]
    assert at.text_input(key="wl-q").value == "crc"
    at.run()
    assert ids(at) == ["SYN-CRC-001"] and address(at, "q") == "crc"


def test_the_sort_and_its_direction_come_from_the_address(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, sort="id")
    assert ids(at) == BOTH
    at = run(tmp_path, monkeypatch, sort="id", rev="1")
    assert ids(at) == BOTH[::-1] and at.checkbox(key="wl-rev").value


@pytest.mark.parametrize("params", [
    {"stage": "<script>alert(1)</script>"}, {"sort": "risk"}, {"gene": "../../etc"},
    {"kind": "real"}, {"q": "x" * 5000}, {"holds": "labs,,nonsense"}, {"open": "maybe"}])
def test_unknown_or_hostile_address_values_are_ignored(tmp_path, monkeypatch, params):
    at = run(tmp_path, monkeypatch, **params)
    assert not at.exception and not at.error
    assert sorted(ids(at)) == BOTH
    assert "<script>" not in shown(at)


def test_a_changed_filter_is_written_to_the_address_beside_nothing_else(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    at.text_input(key="wl-q").input("breast").run()
    assert ids(at) == ["SYN-BREAST-001"] and address(at, "q") == "breast"
    at.multiselect(key="wl-kind").set_value(["synthetic"]).run()
    assert address(at, "kind") == "synthetic" and address(at, "view") is None
    at.button(key="wl-clear").click().run()
    assert address(at, "q") is None and address(at, "kind") is None
    assert sorted(ids(at)) == BOTH and at.text_input(key="wl-q").value == ""


def test_the_filters_come_back_after_a_visit_to_a_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, q="crc")
    at.query_params.clear()      # as ui.go(patient=..., view="file") leaves the address
    at.query_params["patient"], at.query_params["view"] = "SYN-CRC-001", "file"
    at.run()
    assert not at.exception
    at.query_params.clear()      # "All patients": ui.go() with nothing
    at.run()
    assert not at.exception
    assert ids(at) == ["SYN-CRC-001"] and address(at, "q") == "crc"


def test_a_filter_change_runs_no_workbench(tmp_path, monkeypatch):
    from tumorkit import workbench

    calls = []
    wb = workbench.load_all()["labs"]

    def counted(name):
        real = getattr(wb, name)
        return lambda file: calls.append(name) or real(file)

    monkeypatch.setitem(workbench.REGISTRY, "labs", dataclasses.replace(
        wb, alerts=counted("alerts"), findings=counted("findings"), summary=counted("summary")))
    at = run(tmp_path, monkeypatch)
    assert calls  # the first run builds the rows
    before = len(calls)
    at.text_input(key="wl-q").input("breast").run()
    at.checkbox(key="wl-open").check().run()
    at.selectbox(key="wl-sort").select("ID").run()
    assert not at.exception and len(calls) == before


def test_a_review_mark_closes_an_alert_on_the_list(tmp_path, monkeypatch):
    from tumorkit import overview
    from tumorkit.store import Store

    at = run(tmp_path, monkeypatch)
    df = table(at).set_index("ID")
    file_id = next(i for i in BOTH if df.loc[i, "Open alerts"])
    n = int(df.loc[file_id, "Open alerts"])
    f = Store(tmp_path).load(file_id)
    a = next(a for a in overview.queue(f) if a.key)
    Ledger(tmp_path).add(Mark(file_id=file_id, key=a.key, what="alert", verdict="agree",
                              at=now(), version=len(f.versions), text=a.what))
    at.run()
    row = table(at).set_index("ID").loc[file_id]
    assert int(row["Open alerts"]) == n - 1 and int(row["Changed since marked"]) == 0


def test_an_alert_marked_in_other_words_is_open_and_says_so(tmp_path, monkeypatch):
    from tumorkit import overview
    from tumorkit.store import Store

    at = run(tmp_path, monkeypatch, sort="open")
    file_id = ids(at)[0]                     # the file whose top alert weighs the most
    n = int(table(at).set_index("ID").loc[file_id, "Open alerts"])
    f = Store(tmp_path).load(file_id)
    a = overview.queue(f)[0]                 # the top alert, the one the cell shows
    assert a.key
    Ledger(tmp_path).add(Mark(file_id=file_id, key=a.key, what="alert", verdict="agree",
                              at=now(), version=1, text="the words as they read before"))
    at.run()
    row = table(at).set_index("ID").loc[file_id]
    assert int(row["Open alerts"]) == n and int(row["Changed since marked"]) == 1
    assert row["Top open alert"].startswith(a.what)
    assert "changed since it was marked" in row["Top open alert"]


def test_what_changed_since_a_file_was_opened(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert set(table(at)["Changed since you opened it"]) == {"not opened in this session"}
    at.session_state["worklist-seen"] = {"SYN-CRC-001": {"versions": 1, "open": []}}
    at.run()
    changed = table(at).set_index("ID")["Changed since you opened it"]
    assert "new version" in changed["SYN-CRC-001"]
    assert changed["SYN-BREAST-001"] == "not opened in this session"


NOTE = """
import os
from app.views import patients
from tumorkit.store import Store
store = Store(os.environ["TUMORKIT_HOME"])
patients.note_opened(store.load(os.environ["OPEN_FILE"]), store)
patients.render(None, store)
"""


def test_note_opened_records_a_file_opened_from_anywhere(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    run(tmp_path, monkeypatch)  # writes the synthetic patients
    monkeypatch.setenv("OPEN_FILE", "SYN-CRC-001")
    at = AppTest.from_string(NOTE, default_timeout=60).run()
    assert not at.exception
    seen = at.session_state["worklist-seen"]
    assert set(seen) == {"SYN-CRC-001"} and seen["SYN-CRC-001"]["versions"] >= 1
    changed = table(at).set_index("ID")["Changed since you opened it"]
    assert changed["SYN-CRC-001"] == "no change"
    assert changed["SYN-BREAST-001"] == "not opened in this session"


def test_clear_filters_is_drawn_when_a_filter_is_active_and_only_then(tmp_path, monkeypatch):
    def clear(at):
        return [b for b in at.button if b.key == "wl-clear"]

    at = run(tmp_path, monkeypatch, sort="id", rev="1")   # a sort is not a filter
    assert not clear(at) and "shown" not in shown(at)
    at = run(tmp_path, monkeypatch, q="syn")                # active, every row still shown
    assert clear(at) and "· 2 shown" in shown(at)
    at = run(tmp_path, monkeypatch, sort="id", open="1")
    assert clear(at)
    clear(at)[0].click().run()
    assert not clear(at) and address(at, "open") is None and address(at, "sort") == "id"


def test_with_no_file_matching_it_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, q="nothing has this")
    assert not at.exception and not at.dataframe
    assert "No file matches." in shown(at)
