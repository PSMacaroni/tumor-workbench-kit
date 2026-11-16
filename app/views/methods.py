"""Methods and sources: every workbench's rules and where each threshold comes from, every
intake route with its status and the package it needs, and the queue's placeholder weights."""

from __future__ import annotations

import importlib.util

import streamlit as st

from app import ui
from tumorkit import intake, overview, workbench
from tumorkit.model import DISCLAIMER, PLACEHOLDER, TRUST, Source
from tumorkit.workbench import labs


def render(file, store) -> None:
    if file is not None:
        st.markdown(f"**{ui.esc(file.title)}** {ui.synthetic_chip(file)}")
    st.title("Methods and sources")
    st.caption(DISCLAIMER)
    st.markdown(
        "Every finding and alert carries one label: "
        f"{ui.evidence('observed')} measured or recorded (a stated stage, a sequenced variant, a "
        f"sentence of a report), {ui.evidence('model inference')} a prediction with its "
        f"uncertainty, {ui.evidence('hypothesis')} a lead from the literature to check. Every "
        "threshold names its source: a guideline, the literature, a calibration, or a "
        "placeholder that is not validated.")
    for wb in workbench.load_all().values():
        st.markdown(f"#### {ui.esc(wb.title)}")
        st.markdown(f"Status: {ui.chip(wb.status)} · opens entries of kind "
                    + ", ".join(ui.code(k) for k in wb.kinds))
        ui.sources(wb)
        if wb.key == "labs":
            covered = sorted({c for r in labs.RULES for c in r.cancers})
            st.caption(ui.esc(
                f"A rise rule is shipped for {' and '.join(covered)} cancer only, each with its "
                "published source. Every other cancer has none: its values are compared with "
                "their interval only, until a rule with its own source is added."))

    st.markdown("#### Intake routes")
    rows = []
    for a in intake.load_all().values():
        needs = a.needs or "nothing extra"
        if a.needs:
            ok = importlib.util.find_spec(a.needs) is not None
            needs += " (installed)" if ok else " (not installed: refused with the reason)"
        rows.append({"Route": ui.code(a.key), "Title": ui.esc(a.title),
                     "Reads": ui.esc(a.about), "Status": ui.chip(a.status),
                     "Needs": ui.esc(needs)})
    ui.table(rows)

    st.markdown("#### Attention queue order")
    st.markdown(ui.esc(overview.QUEUE_ORDER))
    weight = Source(PLACEHOLDER, "a fixed weight, not fitted to outcomes")
    ui.table([{"Trust": ui.chip(k, ui.TRUST_COLOR[k]), "Weight": ui.code(f"{v:g}"),
               "Source": ui.source(weight)} for k, v in TRUST.items()])
