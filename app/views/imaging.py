"""Imaging: every study in date order with the read its report states, and the reports."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import imaging

READ_COLOR = {"progression": "red", "response": "green", "stable": "blue"}


def render(file, store) -> None:
    wb = ui.top(file, "imaging", "Imaging studies from reports, DICOM headers and records, and "
                                 "what each report states: progression, response or stable "
                                 "disease.")
    rows = imaging.studies(file)
    if not rows:
        st.info("No imaging in this file. Import a radiology report or a DICOM file on Import.")
        ui.bottom(file, wb)
        return
    st.markdown("#### Studies")
    ui.table([{"Date": ui.code(show_date(file, s["date"])),
               "Study": ui.esc(file.entry(s["entry_id"]).name),
               "Modality": ui.esc(s["modality"] or ""), "Body part": ui.esc(s["body_part"] or ""),
               "Stated read": ui.chip(imaging.READ.get(s["status"], s["status"]),
                                      READ_COLOR.get(s["status"], "gray"))
               if s["status"] else
               (f"none: {s['lesions']} lesion measurements only, read on Response"
                if s["lesions"] else "no read stated"),
               "New sites": ui.esc(", ".join(s["new_sites"]))} for s in rows])
    st.caption(f"{ui.evidence('observed')} the read is what the report's sentences state, found "
               "by text rules; the report is the record.")
    st.markdown("#### Reports")
    for s in rows:
        e = file.entry(s["entry_id"])
        d = e.details
        with st.expander(ui.esc(f"{show_date(file, e.date)} · {e.name}")):
            st.caption(f"Entry {ui.code(e.id)} · from {ui.esc(e.source or 'not stated')}")
            aside = (d.get("read") or {}).get("set_aside") or []
            if aside:
                st.markdown("Set aside (negated or hedged): " + "; ".join(
                    ui.esc(f"{a['clause']} ({a['why']})") for a in aside))
            if d.get("header"):
                ui.table([{"Header field": ui.esc(k), "Value": ui.esc(v)}
                          for k, v in d["header"].items()])
            if d.get("text"):
                st.text(d["text"])
    ui.bottom(file, wb)
