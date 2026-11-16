"""Across tests: where two sources in the record disagree, side by side with a button to each,
then what the record lacks, then the rules."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import crosstest


def _open(file, side: dict, key: str, where) -> None:
    """A button to the side's entry: its workbench, the timeline for a treatment or an event, the
    file page for the profile."""
    e = file.entry(side["entry_id"]) if side["entry_id"] else None
    view = "file" if e is None else (e.workbench or crosstest.OPENS.get(e.kind) or "timeline")
    ui.button(f"Open {ui.label_of(view)}", key, where=where, patient=file.id, view=view)


def render(file, store) -> None:
    wb = ui.top(file, "crosstest", "Where two sources in this record disagree, with both sides, "
                                   "and what the record lacks. It never says which side is "
                                   "right.")
    st.markdown("#### Disagreements")
    found = crosstest.discrepancies(file)
    if not found:
        st.caption("No two sources in this record disagree under the rules below.")
    for i, d in enumerate(found):
        with st.container(border=True):
            st.markdown(f"**{ui.esc(d['text'])}**  \n{ui.evidence('observed')} "
                        f"{ui.chip(d['rule'])}")
            for j, (col, side) in enumerate(zip(st.columns(2), d["sides"], strict=True)):
                when = f"  \n{ui.code(show_date(file, side['date']))}" if side["date"] else ""
                col.markdown(f"{ui.esc(side['source'])}{when}  \n**{ui.esc(side['says'])}**")
                if side["sentence"]:
                    col.caption(ui.esc(f"“{side['sentence']}”"))
                _open(file, side, f"crosstest-{i}-{j}", col)
    st.markdown("#### What the record lacks")
    ui.table([{"Gap": ui.esc(g["text"]), "Evidence": ui.evidence("observed"),
               "Entries": " ".join(ui.code(x) for x in g["entry_ids"])}
              for g in crosstest.gaps(file)],
             empty="Nothing under these rules: every kind of test is recorded and none is past "
                   "its cutoff.")
    st.caption("Each gap is a fact about the record, not a request for a test. The staleness "
               "cutoffs are placeholders.")
    st.markdown("#### Rules and sources")
    ui.sources(wb)
