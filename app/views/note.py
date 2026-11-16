"""Case note: a note written through the agent safety layer, sentence by sentence with the
labels of what each sentence cites and the entries behind it, what was withheld, and the spend
against the cap.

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

SUPPORTED = (
    "What supported means here: every date, number with its unit, name, quote and link in the "
    "sentence was found in the tool results. It does not check what the sentence says about "
    "them (a rise written as a fall, a relation between two facts), drug names in lower case, "
    "or the context of a bare number. Recommending language is caught by a list of phrases. A "
    "sentence with nothing to look up is not checked. The chips are the labels of what a "
    "sentence cites, not a label of the sentence. Read the entries behind each sentence.")


def _ref(file, ref: str) -> str:
    e = file.entry(ref)
    if e is None:
        return ui.code(ref)
    return f"{ui.code(ref)} {ui.esc(e.name)} ({ui.esc(show_date(file, e.date))})"


def render(file, store) -> None:
    ui.header(file, "Case note")
    st.markdown("A note on this file written through the agent safety layer: every date, value, "
                "name and quote in a sentence is looked up in what the tools returned, and a "
                "sentence with one that is not found is withheld. " + ui.chip("implemented"))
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
    else:
        st.caption(SUPPORTED)
    for i, s in enumerate(n.sentences, start=1):
        if not s["checked"]:
            st.markdown(f"{i}. {ui.esc(s['sentence'])}  \n{ui.chip('not checked', 'orange')} "
                        "nothing in it to look up")
            continue
        labels = dict.fromkeys(r["evidence"] for r in s["refs"])
        chips = " ".join(ui.evidence(label) for label in labels) or ui.chip("cites no item")
        st.markdown(f"{i}. {ui.esc(s['sentence'])}  \n{chips} labels of the entries and "
                    "findings this sentence cites")
        behind = s["entries"] or [r["ref"] for r in s["refs"]]
        st.caption("Rests on: " + ("; ".join(_ref(file, r) for r in behind) if behind else
                                   "no single entry or finding"))
    st.markdown("#### Withheld")
    ui.table([{"Sentence": ui.esc(w["sentence"]), "Why": ui.esc(w["why"])} for w in n.withheld],
             empty="Nothing withheld.")
    st.markdown("#### Spend")
    st.caption(ui.esc(
        f"${n.spend_usd:.4f} of the ${script['cap_usd']:.2f} replay cap over {n.steps} calls, "
        f"at {script.get('price_note') or 'the price the script states'}. A replay spends "
        "nothing; the figures show how the cap is counted."))
    st.caption(DISCLAIMER)
