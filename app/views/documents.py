"""Documents: the facts found in each report with the sentence behind each, and the reports."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit.model import QUEUED, by_date, show_date
from tumorkit.workbench import documents


def render(file, store) -> None:
    wb = ui.top(file, "documents", "Reports and notes: the facts the rules find in each, quoted "
                                   "with their sentence, and facts two documents state "
                                   "differently.")
    docs = by_date(e for e in file.active if e.kind in documents.KINDS)
    if not docs:
        st.info("No documents in this file. Import a report as text or PDF on Import.")
        ui.bottom(file, wb)
        return
    differ = {c["name"] for c in documents.conflicts(file)}
    st.markdown("#### Facts stated")
    ui.table([{"Fact": ui.esc(f["name"]) + (" " + ui.chip("stated differently", "orange")
                                             if f["name"] in differ else ""),
               "Value": ui.esc(f["value"]),
               "Document": ui.esc(file.entry(f["entry_id"]).name),
               "Date": ui.code(show_date(file, f["date"])),
               "Sentence": ui.esc(f["sentence"])} for f in documents.facts(file)],
             empty="The rules found no facts in these documents.")
    st.caption(f"{ui.evidence('observed')} each value is quoted from its document by text rules; "
               "the document is the record.")
    st.markdown("#### Documents")
    for e in docs:
        d = e.details
        pages = f", {d['pages']} pages" if d.get("pages") else ""
        with st.expander(ui.esc(f"{show_date(file, e.date)} · {e.name} "
                                f"({d.get('doc_type') or e.kind}{pages})")):
            if e.status == QUEUED:
                st.info(ui.esc(f"Waiting for a reader: "
                               f"{d.get('queued_reason') or 'no text found'}."))
            st.caption(f"Entry {ui.code(e.id)} · from {ui.esc(e.source or 'not stated')}")
            st.text(d.get("text") or "")
    ui.bottom(file, wb)
