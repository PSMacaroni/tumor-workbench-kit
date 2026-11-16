"""The app draws every screen of both synthetic patients (streamlit.testing AppTest)."""

import json

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tumorkit.store import Store  # noqa: E402


def run(tmp_path, monkeypatch, **query):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    # streamlit 1.67 resolves a relative path against this test file, not the working directory
    at = AppTest.from_file("../app/streamlit_app.py", default_timeout=60)
    for k, v in query.items():
        at.query_params[k] = v
    return at.run()


def shown(at) -> str:
    """Every text, label and table cell in the main column. ``str(at.main)`` lists the elements
    but not their text in streamlit 1.67."""
    out = []

    def walk(node):
        for attr in ("value", "label"):
            try:
                v = getattr(node, attr, None)
            except Exception:  # noqa: BLE001  an element without that field
                continue
            if v is not None:
                out.append(v.to_string() if hasattr(v, "to_string") else str(v))
        for child in getattr(node, "children", {}).values():
            walk(child)

    walk(at.main)
    return "\n".join(out)


def said(elements) -> str:
    """The text of error, warning or success boxes, without Markdown's escapes."""
    return "\n".join(e.value.replace("\\", "") for e in elements)


SYNTHETIC_CHIP = "-badge[Synthetic]"  # the chip beside the title, not the title's own word


def test_the_list_shows_both_synthetic_patients(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    assert not at.exception
    assert "SYN-BREAST-001" in shown(at) and "SYN-CRC-001" in shown(at)


@pytest.mark.parametrize(
    "view", ["file", "labs", "sequencing", "documents", "imaging", "timeline", "import"])
@pytest.mark.parametrize("patient", ["SYN-BREAST-001", "SYN-CRC-001"])
def test_every_view_of_both_patients_draws(tmp_path, monkeypatch, view, patient):
    at = run(tmp_path, monkeypatch, patient=patient, view=view)
    assert not at.exception
    assert SYNTHETIC_CHIP in shown(at)


def test_the_file_page_carries_the_disclaimer_and_the_queue_labels(tmp_path, monkeypatch):
    from tumorkit.model import DISCLAIMER

    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="file")
    assert DISCLAIMER in shown(at)
    assert "observed" in shown(at)


def test_methods_names_the_egtm_source_and_the_placeholder_weights(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, view="methods")
    assert not at.exception
    text = shown(at)
    assert "EGTM" in text
    assert "placeholder" in text.lower()
    assert "observed fact, no threshold" in text


def test_a_broken_file_is_listed_not_fatal(tmp_path, monkeypatch):
    run(tmp_path, monkeypatch)  # the first run writes the synthetic patients
    (tmp_path / "BROKEN-1.json").write_text(json.dumps({"schema": 2}), encoding="utf-8")
    at = run(tmp_path, monkeypatch)
    assert not at.exception
    text = shown(at)
    assert "SYN-BREAST-001" in text and "BROKEN-1" in text and "schema" in text
    opened = run(tmp_path, monkeypatch, patient="BROKEN-1", view="file")
    assert not opened.exception
    assert "BROKEN-1" in said(opened.error)


def test_an_unknown_patient_or_view_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="P-9999", view="file")
    assert not at.exception
    assert "P-9999" in said(at.error)
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="nonsense")
    assert not at.exception
    assert "nonsense" in said(at.error)


def test_an_example_import_is_previewed_then_saved(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="import")
    before = len(Store(tmp_path).load("SYN-CRC-001").versions)
    at.selectbox(key="example").select("labs_csv").run()
    at.button(key="try-example").click().run()
    assert not at.exception
    assert "Accepted" in shown(at)
    assert len(Store(tmp_path).load("SYN-CRC-001").versions) == before  # nothing saved yet
    at.button(key="save-import").click().run()
    assert not at.exception
    assert len(Store(tmp_path).load("SYN-CRC-001").versions) == before + 1


def test_the_same_example_twice_is_already_in_the_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="import")
    at.selectbox(key="example").select("labs_csv").run()
    at.button(key="try-example").click().run()
    at.button(key="save-import").click().run()
    saved = len(Store(tmp_path).load("SYN-CRC-001").versions)
    assert not at.exception
    at.button(key="try-example").click().run()  # the same example again
    assert not at.exception
    assert "Already in the file" in shown(at)
    assert at.button(key="save-import").disabled
    assert len(Store(tmp_path).load("SYN-CRC-001").versions) == saved


def _patient_json(at, monkeypatch, file_id=None):
    """Offer the patient JSON example (with its id changed when ``file_id`` is given)."""
    import dataclasses

    from tumorkit import intake

    adapter = intake.load_all()["patient_json"]
    if file_id is not None:
        data = json.loads(adapter.example)
        data["id"] = file_id
        adapter = dataclasses.replace(adapter, example=json.dumps(data).encode())
        monkeypatch.setitem(intake.ADAPTERS, "patient_json", adapter)
    at.selectbox(key="example").select("patient_json").run()
    at.button(key="try-example").click().run()
    assert not at.exception
    at.button(key="save-import").click().run()
    assert not at.exception
    return at


def test_a_patient_json_is_saved_as_a_new_patient(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="import")
    _patient_json(at, monkeypatch)
    store = Store(tmp_path)
    assert "S-0001" in store.ids()
    assert "S-0001" in str(at.query_params["patient"])  # the new file is open
    assert "S-0001" in said(at.success)
    at.query_params["patient"], at.query_params["view"] = "SYN-CRC-001", "import"
    at.run()
    assert not any(b.key == "save-import" for b in at.button)  # its preview does not come back


@pytest.mark.parametrize("bad", ["Patient 1", "a/b"])
def test_a_patient_json_with_an_unusable_id_gets_a_new_one(tmp_path, monkeypatch, bad):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="import")
    _patient_json(at, monkeypatch, bad)
    store = Store(tmp_path)
    assert "P-0001" in store.ids() and store.load("P-0001").title
    assert "P-0001" in said(at.success)


def test_withdrawing_an_entry_asks_for_a_reason(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="import")
    file = Store(tmp_path).load("SYN-CRC-001")
    target = file.active[0].id
    at.selectbox(key="withdraw-entry").select(target)
    at.button(key="withdraw").click().run()
    assert not at.exception and at.error  # it says why nothing happened
    assert Store(tmp_path).load("SYN-CRC-001") == file  # and nothing changed
    at.text_input(key="withdraw-reason").input("Entered in the wrong file").run()
    at.button(key="withdraw").click().run()
    assert not at.exception
    after = Store(tmp_path).load("SYN-CRC-001")
    assert after.latest.withdrawn == (target,)
    assert after.latest.event == "Entered in the wrong file"


def test_a_new_patient_is_saved_as_a_local_file(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch)
    at.text_input(key="new-title").input("Patient seen in clinic")
    at.text_input(key="new-cancer").input("Breast")
    at.button(key="FormSubmitter:new-patient-Create the file").click().run()
    assert not at.exception
    store = Store(tmp_path)
    made = [store.load(i) for i in store.ids() if i.startswith("P-")]
    assert len(made) == 1 and made[0].kind == "local" and made[0].cancer == "breast"
    opened = run(tmp_path, monkeypatch, patient=made[0].id, view="file")
    assert not opened.exception
    assert SYNTHETIC_CHIP not in shown(opened)  # a local file is not marked Synthetic
