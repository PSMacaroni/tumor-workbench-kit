"""The Study section of the import page (no patient open): preview, the license gate, then save;
and the shell's way there, from the patient list to ``?view=import``."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

from tumorkit.store import Store  # noqa: E402

SCRIPT = """
import os
from app import ui
from app.views import imports
from tumorkit.store import Store
ui.flash()
imports.render(None, Store(os.environ["TUMORKIT_HOME"]))
"""


def page(tmp_path, monkeypatch):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    return AppTest.from_string(SCRIPT, default_timeout=60).run()


def shell(tmp_path, monkeypatch, **query):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path))
    at = AppTest.from_file("../app/streamlit_app.py", default_timeout=60)
    for k, v in query.items():
        at.query_params[k] = v
    return at.run()


def said(elements) -> str:
    return "\n".join(e.value.replace("\\", "") for e in elements)


def markdown(at) -> str:
    return "\n".join(str(m.value) for m in at.markdown)


def example(at):
    at.button(key="study-try").click().run()
    return at.text_input(key="study-license").input("CC0 1.0 (synthetic example)").run()


def test_the_example_study_needs_a_license_then_saves_three_synthetic_files(tmp_path,
                                                                             monkeypatch):
    at = page(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    at.button(key="study-try").click().run()
    assert "no license stated" in said(at.error)
    assert not [b for b in at.button if b.key == "study-save"]
    at.text_input(key="study-license").input("CC0 1.0 (synthetic example)").run()
    assert not at.exception and not at.error
    assert "Patients found (3)" in markdown(at) and "Refused (" in markdown(at)
    at.button(key="study-save").click().run()
    assert not at.exception
    files = [Store(tmp_path).load(i) for i in Store(tmp_path).ids()]
    assert len(files) == 3 and {f.kind for f in files} == {"synthetic"}
    assert {f.dates for f in files} == {"relative"}
    assert "Saved 3 new patient files" in said(at.success)


def test_the_same_study_a_second_time_saves_nothing_and_says_so(tmp_path, monkeypatch):
    at = example(page(tmp_path, monkeypatch))
    at.button(key="study-save").click().run()
    before = sorted(Store(tmp_path).ids())
    at = example(page(tmp_path, monkeypatch))
    assert "3 of these patients are already files (P-0001, P-0002, P-0003)" in said(at.info)
    assert "nothing to save" in said(at.info)
    assert not [b for b in at.button if b.key == "study-save"]
    assert sorted(Store(tmp_path).ids()) == before


def test_a_study_without_a_cancer_cannot_be_saved(tmp_path, monkeypatch):
    from tumorkit.intake import cbioportal

    monkeypatch.setitem(cbioportal.EXAMPLE, "meta_study.txt", b"cancer_study_identifier: x\n")
    at = example(page(tmp_path, monkeypatch))
    assert "say which cancer" in said(at.error)
    at.text_input(key="study-cancer").input("breast").run()
    assert not at.error and [b for b in at.button if b.key == "study-save"]


def test_the_shell_opens_the_study_section_from_the_patient_list(tmp_path, monkeypatch):
    at = shell(tmp_path, monkeypatch)
    assert not at.exception and [b for b in at.button if b.key == "import-study"]
    at = shell(tmp_path, monkeypatch, view="import")
    assert not at.exception and not at.error
    assert "A cBioPortal study" in markdown(at)
    assert [b for b in at.button if b.key == "study-try"]
