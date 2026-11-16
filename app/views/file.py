"""The file: its profile, a card per workbench and the attention queue across them."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit import overview, workbench
from tumorkit.model import DISCLAIMER

PROFILE = (("sex", "Sex"), ("birth_year", "Birth year"), ("diagnosis", "Diagnosis"),
           ("stage", "Stage"))
LINES = 2  # finding lines on a card; the rest are in the workbench's view


def _short(text: str, n: int = 140) -> str:
    return text if len(text) <= n else text[:n].rsplit(" ", 1)[0] + " …"


def render(file, store) -> None:
    ui.header(file)
    st.caption(DISCLAIMER)
    p = file.profile
    st.markdown("#### Profile")
    pairs = [(label, p[k]) for k, label in PROFILE if p.get(k) not in (None, "")]
    markers = p.get("biomarkers") or {}
    if isinstance(markers, dict) and markers:
        pairs.append(("Biomarkers", ", ".join(f"{k} {v}" for k, v in markers.items())))
    if pairs:
        ui.strip(pairs)
        st.caption(f"{ui.evidence('observed')} as recorded in the file's versions; the Timeline "
                   "shows when each field changed.")
    else:
        st.caption("No profile fields recorded.")

    st.markdown("#### Workbenches")
    cards = overview.cards(file)
    benches = workbench.load_all()
    for col, c in zip(st.columns(len(cards)), cards, strict=True):
        box = col.container(border=True)
        box.markdown(f"**{ui.esc(c['title'])}** {ui.chip(c['status'])}  \n{ui.esc(c['headline'])}")
        # card lines are the workbench's findings, each with its label; a summary line that is
        # not a finding (a document waiting for a reader) stays plain
        found = benches[c["key"]].findings(file)
        texts = {f.text for f in found}
        for f in found[:LINES]:
            box.caption(f"{ui.evidence(f.evidence)} {ui.esc(_short(f.text))}")
        if len(found) > LINES:
            box.caption(f"and {len(found) - LINES} more")
        for line in (x for x in c["lines"] if x not in texts):
            box.caption(ui.esc(_short(line)))
        ui.button(f"Open {c['title']}", f"card-{c['key']}", where=box, patient=file.id,
                  view=c["key"])

    st.markdown("#### Attention queue")
    ui.alerts(file, overview.queue(file), open_buttons=True, key="queue")
    st.caption(ui.esc(overview.QUEUE_ORDER))
