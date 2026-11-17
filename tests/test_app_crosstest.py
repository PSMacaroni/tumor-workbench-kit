"""The Across tests page draws through the shell on both synthetic patients and on a file with
a profile disagreement (streamlit.testing AppTest). Until the lead adds "crosstest" to
``WORKBENCHES``, each test adds it here."""

import pytest

pytest.importorskip("streamlit")

from test_app import SYNTHETIC_CHIP, run, shown  # noqa: E402

from tumorkit import workbench  # noqa: E402
from tumorkit.model import Entry, add_version, new_file  # noqa: E402
from tumorkit.store import Store  # noqa: E402


@pytest.fixture(autouse=True)
def registered(monkeypatch):
    if "crosstest" not in workbench.WORKBENCHES:
        monkeypatch.setattr(workbench, "WORKBENCHES", workbench.WORKBENCHES + ("crosstest",))


def plain(at) -> str:
    return shown(at).replace("\\", "")  # without Markdown's escapes


def test_the_breast_patient_shows_both_sides_of_each_disagreement(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-BREAST-001", view="crosstest")
    assert not at.exception
    text = plain(at)
    assert SYNTHETIC_CHIP in shown(at)
    assert "Two documents state Grade differently" in text
    assert "Lumpectomy, left breast (pathology report, 2024-04-15)" in text
    assert "Core biopsy, left breast (pathology report, 2024-03-06)" in text
    assert "Nottingham grade 3" in text  # the sentence behind a side
    assert "Rules and sources" in text and "placeholder" in text
    assert any(b.key == "crosstest-0-0" for b in at.button)


def test_the_colorectal_patient_has_nothing_to_show_and_says_so(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="crosstest")
    assert not at.exception
    text = plain(at)
    assert "No two sources in this record disagree" in text
    assert "Nothing under these rules" in text


def test_a_button_opens_the_side_entry_and_the_profile_side_opens_the_file(tmp_path, monkeypatch):
    file = new_file("P-0001", "Synthetic patient for a test", "breast", kind="synthetic",
                    profile={"biomarkers": {"HER2": "negative"}})
    file = add_version(file, [Entry(
        kind="pathology", name="Excision", date="2026-02-10", workbench="documents",
        details={"doc_type": "pathology report", "text": "HER2: positive.",
                 "facts": [{"name": "HER2", "value": "positive", "sentence": "HER2: positive."}]})])
    Store(tmp_path).save(file)
    at = run(tmp_path, monkeypatch, patient="P-0001", view="crosstest")
    assert not at.exception
    assert "the profile (set in version 1) holds HER2 negative" in plain(at)
    assert [b.label for b in at.button if b.key.startswith("crosstest-")] == [
        "Open Documents", "Open File"]
    at.button(key="crosstest-0-0").click().run()
    assert "documents" in str(at.query_params["view"])
    at.query_params["view"] = "crosstest"
    at.run()
    at.button(key="crosstest-0-1").click().run()
    assert "file" in str(at.query_params["view"])


def test_outside_text_is_escaped_once(tmp_path, monkeypatch):
    def report(name, day, value):
        return Entry(kind="pathology", name=name, date=day, workbench="documents",
                     details={"doc_type": "pathology report", "text": "",
                              # not a fact that may differ by specimen (documents.MANY)
                              "facts": [{"name": "Histology", "value": value,
                                         "sentence": f"Histology: {value}."}]})

    file = new_file("P-0001", "Synthetic patient for a test", "breast", kind="synthetic")
    file = add_version(file, [report("Biopsy & *core*", "2026-01-05", "ductal")])
    file = add_version(file, [report("Excision", "2026-02-10", "lobular & *mixed*")])
    Store(tmp_path).save(file)
    at = run(tmp_path, monkeypatch, patient="P-0001", view="crosstest")
    assert not at.exception
    raw = shown(at)
    assert r"lobular & \*mixed\*" in raw and r"Biopsy & \*core\*" in raw  # one escape each
    assert r"\\*" not in raw and "&amp;" not in raw


def test_the_sidebar_names_the_page(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch, patient="SYN-CRC-001", view="file")
    assert not at.exception
    assert any(b.label == "Across tests" for b in at.sidebar.button)
