"""Case note: a note written through the agent safety layer, sentence by sentence with the
evidence label and the entries behind each, what was withheld, and the spend against the cap.

The kit ships no model client, so this page replays a saved, hand-written conversation
(``tumorkit/examples/notes/<file id>.json``) for the synthetic patients. No network.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import streamlit as st

from app import ui
from tumorkit.agent import note
from tumorkit.agent.budget import Budget
from tumorkit.model import DISCLAIMER, show_date


def _ref(file, ref: str) -> str:
    e = file.entry(ref)
    if e is None:
        return ui.code(ref)
    return f"{ui.code(ref)} {ui.esc(e.name)} ({ui.esc(show_date(file, e.date))})"


def render(file, store) -> None:
    ui.header(file, "Case note")
    st.markdown("A note on this file written through the agent safety layer: every sentence is "
                "checked against what the tools returned, and one that is not supported is "
                "withheld. " + ui.chip("implemented"))
    try:
        script = note.script_for(file)
    except ValueError as err:
        st.error(ui.esc(f"The saved conversation for this file cannot be read: {err}"))
        return
    if script is None:
        st.info("No saved conversation for this file. A note needs a language-model client, "
                "which this kit does not ship yet, or a saved conversation in "
                f"tumorkit/examples/notes/{ui.esc(file.id)}.json for a synthetic file.")
        return
    st.warning("Replay of a saved conversation on a synthetic patient: written by hand for the "
               "kit, not a language model's output. No service was called.")
    with tempfile.TemporaryDirectory() as tmp:  # a replay spends nothing real
        budget = Budget(Path(tmp) / "replay.sqlite", script["cap_usd"])
        n = note.write(file, note.ScriptedClient(script["answers"]), budget,
                       price=script["price_per_m"])
    if n.stopped:
        st.error(ui.esc(f"The run stopped: {n.stopped}"))
    st.markdown("#### The note")
    if not n.sentences:
        st.caption("No supported sentence.")
    for i, s in enumerate(n.sentences, start=1):
        labels = dict.fromkeys(r["evidence"] for r in s["refs"])
        chips = " ".join(ui.evidence(label) for label in labels) or ui.chip("nothing to trace")
        st.markdown(f"{i}. {ui.esc(s['sentence'])}  \n{chips}")
        behind = s["entries"] or [r["ref"] for r in s["refs"]]
        st.caption("Rests on: " + ("; ".join(_ref(file, r) for r in behind) if behind else
                                   "no date, name or value in it to trace"))
    st.markdown("#### Withheld")
    ui.table([{"Sentence": ui.esc(w["sentence"]), "Why": ui.esc(w["why"])} for w in n.withheld],
             empty="Nothing withheld: every sentence is supported by the tool results.")
    st.markdown("#### Spend")
    st.caption(ui.esc(
        f"${n.spend_usd:.4f} of the ${script['cap_usd']:.2f} replay cap over {n.steps} calls, "
        f"at {script.get('price_note') or 'the price the script states'}. A replay spends "
        "nothing; the figures show how the cap is counted."))
    st.caption(DISCLAIMER)
