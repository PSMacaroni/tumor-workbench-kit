"""ctDNA: tracked variants across blood draws, their calls against the detection limit,
molecular response, origin, and what published trials studied, for clinician review."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import ctdna
from tumorkit.workbench import ctdna_rules as rules

CALL_COLOR = {"new": "red", "rising": "red", "falling": "green", "cleared": "green",
              "stable": "blue", "detected": "blue"}


def _value(r) -> str:
    if r["detected"]:
        return ctdna.pct(r["vaf"]) or "detected"
    if r["call"] in (ctdna.NOT_ON_ASSAY, ctdna.NOT_STATED):
        return r["call"]
    return f"not detected (<{ctdna.pct(r['limit'])})"


def _met(v) -> str:
    return {True: "met", False: "not met", None: "not applicable"}.get(v, "")


def render(file, store) -> None:
    wb = ui.top(file, "ctdna", "Circulating tumor DNA across blood draws: each tracked variant's "
                              "allele fraction against the assay's detection limit, how it moved "
                              "on treatment (molecular response), variants seen for the first "
                              "time, and which may come from blood cells. It follows the disease "
                              "between scans; it does not say what to give.")
    rows = ctdna.series(file)
    if not ctdna.draws(file):
        st.info("No plasma (ctDNA) sample in this file. Import a ctDNA results CSV on Import, or "
                "a sequencing file marked as plasma.")
        ui.bottom(file, wb)
        return
    st.markdown("#### Allele fraction across draws")
    st.caption(f"{ui.evidence('observed')} allele fractions as each sample reports them; the file "
               "stores fractions, the page shows percent. Only detected values are drawn.")
    points = [{"date": show_date(file, r["date"]), "day": r["date"],
               "variant": f"{r['gene']} {r['change']}", "percent": 100 * r["vaf"],
               "call": r["call"], "pointer": r["pointer"]}
              for r in rows if r["detected"] and r["vaf"] is not None]
    if points:
        chart = alt.Chart(pd.DataFrame(points)).mark_line(point=True).encode(
            x=alt.X("day:T", title="draw"), y=alt.Y("percent:Q", title="allele fraction, %"),
            color=alt.Color("variant:N", title="variant"),
            tooltip=["date", "variant", "percent", "call", "pointer"])
        st.altair_chart(chart, width="stretch")
    else:
        st.caption("No detected allele fraction to draw.")
    st.markdown("#### Calls draw by draw")
    st.caption("\"Not detected\" only where the sample states it looked for the variant; "
               "otherwise \"not on the assay\" or \"coverage not stated\". Rising, falling, "
               f"cleared: {ui.source(rules.RISE_SOURCE)}")
    ui.table([{"": ui.esc(r["pointer"]), "Date": ui.code(show_date(file, r["date"])),
               "Variant": ui.esc(f"{r['gene']} {r['change']}"), "Value": ui.esc(_value(r)),
               "Call": ui.chip(r["call"], CALL_COLOR.get(r["call"], "gray")),
               "Rule": ui.esc(r["rule"]), "Limit from": ui.esc(r["limit_source"]),
               "Treatment that day": ui.esc(", ".join(r["therapy"])),
               "Origin": ui.esc(r["origin"])} for r in rows])
    st.markdown("#### Molecular response (ctDNA)")
    st.caption("Not the RECIST response of the Response page: the change in circulating tumor "
               "DNA between a baseline draw and a later one. The MR50, MR90 and MR100 (clearance) "
               f"definitions are side by side; {ui.esc(rules.NO_CONSENSUS)}.")
    found = ctdna.response(file)
    ui.table([{"Metric": ui.esc(m["metric"]),
               "Baseline": ui.code(show_date(file, m["baseline_date"])),
               "Later draw": ui.code(show_date(file, m["on_date"])),
               "Baseline chosen as": ui.esc(m["basis"]),
               "Before": ctdna.pct(m["before"]), "After": ctdna.pct(m["after"]),
               "Change": "" if m["change_pct"] is None else f"{m['change_pct']:+.0f}%",
               "MR50": _met(m["met"].get("MR50", "")), "MR90": _met(m["met"].get("MR90", "")),
               "MR100": _met(m["met"].get("MR100", "")), "Result": ui.esc(m["band"])}
              for m in found], empty="Molecular response needs two draws, the first before the "
                                     "later one's treatment began.")
    st.caption(f"Molecular response cut-offs: {ui.source(rules.MR_SOURCE)}")
    st.markdown("#### Where each variant may come from")
    ui.table([{"Variant": ui.esc(f"{o['gene']} {o['change']}"), "Origin": ui.esc(o["origin"]),
               "In the tumor picture": "yes" if o["in_picture"] else "no",
               "Why": ui.esc(o["why"]), "Pattern": ui.esc(o["pattern"])}
              for o in ctdna.origins(file)])
    st.caption(f"Clonal hematopoiesis: {ui.source(rules.CH_SOURCE)}")
    items = ctdna.triggers(file)
    if items:
        st.markdown("#### What a published trial studied")
        st.caption(f"{ui.evidence('hypothesis')} a call that matches a trial's situation, set "
                   "beside what this record shows, for clinician review.")
        for t in items:
            st.markdown(f"**{ui.esc(t['pointer'])}** {ui.esc(t['what'])}")
            ui.table([{"Aspect": ui.esc(a), "What the trial studied": ui.esc(s),
                       "This record": ui.esc(r)} for a, s, r in t["compare"]])
            st.caption(" · ".join(ui.esc(s) for s in t["sources"]))
    st.markdown("#### Low shedding")
    shed = ctdna.low_shedding(file)
    if shed:
        st.markdown("\n".join(f"- {ui.esc(s['what'])}" for s in shed))
    else:
        st.caption("Every draw that looked for a tumor-matched variant detected one.")
    st.markdown("#### Against progression and the tumor marker")
    lag = ctdna.lead_lag(file)
    if lag:
        st.markdown("\n".join(f"- {ui.esc(x['pointer'])} {ui.esc(x['what'])}" for x in lag))
        st.caption("An observed order of events in this record, not a validated lead time.")
    else:
        st.caption("No new or rising call to set against them.")
    st.markdown("#### What ctDNA cannot see")
    st.markdown("\n".join(f"- {ui.esc(c)}" for c in rules.CANNOT_SEE))
    ui.bottom(file, wb)
