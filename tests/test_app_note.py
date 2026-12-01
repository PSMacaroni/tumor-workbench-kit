"""The case note view (app/views/note.py) with AppTest. The shell does not open it yet, so each
test runs a small script that calls the view's render."""

import json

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
    assert "labels of the entries and findings this sentence cites" in shown
    assert "What supported means here" in shown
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


def test_withheld_and_unchecked_sentences_are_shown_as_such(tmp_path, monkeypatch):
    from tumorkit.agent import note

    script = {"synthetic": "Hand-written replay on a synthetic patient, for this test.",
              "patient": "SYN-CRC-001", "price_per_m": [3.0, 15.0], "cap_usd": 1.0,
              "answers": [
                  {"text": "", "tool_calls": [{"name": "timeline", "args": {}}],
                   "usage": {"input_tokens": 100, "output_tokens": 10}},
                  {"text": "FOLFOX with bevacizumab started on 2025-07-07.\n"
                           "CEA was 12 ng/mL on 2025-10-21.\nThe course is reviewed often.",
                   "usage": {"input_tokens": 100, "output_tokens": 10}}]}
    (tmp_path / "SYN-CRC-001.json").write_text(json.dumps(script), encoding="utf-8")
    monkeypatch.setattr(note, "SCRIPTS", tmp_path)
    at = run("SYN-CRC-001")
    assert not at.exception
    shown = text(at)
    assert "badge[not checked]" in shown and "The course is reviewed often." in shown
    [table] = at.table
    cells = table.value.to_string()
    assert "CEA was 12 ng/mL" in cells.replace("\\", "") and "12 ng/mL" in cells