"""The Study section of the import page (no patient open): preview, the license gate, then save.
The shell does not route ``view=import`` without a patient yet, so the page is drawn directly."""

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


def said(elements) -> str:
    return "\n".join(e.value.replace("\\", "") for e in elements)


def test_the_example_study_needs_a_license_then_saves_three_synthetic_files(tmp_path,
                                                                             monkeypatch):
    at = page(tmp_path, monkeypatch)
    assert not at.exception and not at.error
    at.button(key="study-try").click().run()
    assert "no license stated" in said(at.error)
    assert not [b for b in at.button if b.key == "study-save"]
    at.text_input(key="study-license").input("CC0 1.0 (synthetic example)").run()
    assert not at.exception and not at.error
    text = "\n".join(str(m.value) for m in at.markdown)
    assert "Patients found (3)" in text and "Refused (" in text
    at.button(key="study-save").click().run()
    assert not at.exception
    files = [Store(tmp_path).load(i) for i in Store(tmp_path).ids()]
    assert len(files) == 3 and {f.kind for f in files} == {"synthetic"}
    assert {f.dates for f in files} == {"relative"}
    assert "Saved 3 new patient files" in said(at.success)


def test_a_study_without_a_cancer_cannot_be_saved(tmp_path, monkeypatch):
    from tumorkit.intake import cbioportal

    monkeypatch.setitem(cbioportal.EXAMPLE, "meta_study.txt", b"cancer_study_identifier: x\n")
    at = page(tmp_path, monkeypatch)
    at.button(key="study-try").click().run()
    at.text_input(key="study-license").input("CC0").run()
    assert "say which cancer" in said(at.error)
    at.text_input(key="study-cancer").input("breast").run()
    assert not at.error and [b for b in at.button if b.key == "study-save"]
