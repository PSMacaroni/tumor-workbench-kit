"""The case note view (app/views/note.py) with AppTest. The shell does not open it yet, so each
test runs a small script that calls the view's render."""

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

SCRIPT = """
from dataclasses import replace
from app.views import note as view
from tumorkit import synthetic
file = next(f for f in synthetic.build() if f.id == {pid!r})
view.render(replace(file, kind={kind!r}), None)
"""


def run(pid, kind="synthetic"):
    return AppTest.from_string(SCRIPT.format(pid=pid, kind=kind), default_timeout=60).run()


def text(at) -> str:
    out = [m.value for m in at.markdown] + [c.value for c in at.caption]
    out += [x.value for x in (*at.warning, *at.info, *at.error)]
    return "\n".join(out).replace("\\", "")


@pytest.mark.parametrize("pid", ["SYN-BREAST-001", "SYN-CRC-001"])
def test_the_replay_shows_each_sentence_with_its_label_and_entries(pid):
    at = run(pid)
    assert not at.exception
    shown = text(at)
    assert "Replay of a saved conversation on a synthetic patient" in shown
    assert "not a language model's output" in shown
    assert "badge[observed]" in shown and "Rests on:" in shown
    assert "Nothing withheld" in shown
    assert "replay cap" in shown
    assert not at.error


def test_the_breast_note_names_its_entries():
    shown = text(run("SYN-BREAST-001"))
    assert "ESR1 p.Y537S" in shown and "e0032" in shown and "SYN-BREAST-001-P2" in shown


def test_without_a_script_the_view_says_what_is_needed():
    at = run("SYN-CRC-001", kind="local")
    assert not at.exception
    shown = text(at)
    assert "No saved conversation for this file" in shown
    assert "Replay" not in shown
