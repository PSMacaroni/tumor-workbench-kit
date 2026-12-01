"""Response: the RECIST 1.1 arithmetic on the recorded lesion measurements, scan by scan."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import response

COLOR = {"CR": "green", "PR": "green", "SD": "blue", "non-CR/non-PD": "blue", "PD": "red",
         "NE": "gray"}


def _pct(x) -> str:
    return "" if x is None else f"{x:+}%"  # the engine's rounding: two decimals at a threshold


def _mm(x) -> str:
    return "" if x is None else f"{x:g}"


def _chip(code) -> str:
    return ui.chip(code, COLOR.get(code, "gray")) if code else ""


def render(file, store) -> None:
    wb = ui.top(file, "response", "Tumor measurements over time: the target sum, its baseline and "
                                  "nadir, and the response at each scan and overall by the "
                                  "RECIST 1.1 arithmetic, computed from recorded measurements. "
                                  "Not a radiologist's read.")
    points = response.assessments(file)
    if not points:
        st.info("No lesion measurements in this file. Import a lesion measurements CSV on "
                "Import.")
        ui.bottom(file, wb)
        return
    if not response.applies(file):
        st.warning(ui.esc(response.checks(file)[0]))
        ui.bottom(file, wb)
        return
    tps = response.timepoints(file)
    runs = response.courses(file)
    st.markdown("#### Time points")
    st.caption(f"{ui.evidence('observed')} each call is the published arithmetic on the recorded "
               "measurements, not a radiologist's read; the comparisons use the exact sums. Each "
               "line of treatment is a course with its own baseline, as "
               "trials assess a line.")
    for c in runs:
        line = f", line {c['line']}" if c["line"] else ""
        st.markdown(f"**Course {c['course']}{ui.esc(line)}.** Baseline: "
                    f"{ui.esc(c['baseline_basis'])}.")
    ui.table([{"Course": str(p["course"]), "Date": ui.code(show_date(file, p["date"])),
               "Target sum (mm)": _mm(p["target_sum"]) + ("" if p["complete"] or
                                                          p["target_sum"] is None else " partial"),
               "From baseline": _pct(p["pct_baseline"]), "From nadir": _pct(p["pct_nadir"]),
               "Nadir (mm)": _mm(p["nadir_sum"]), "Target": _chip(p["target"]),
               "Non-target": _chip(p["non_target"]), "New lesion": "yes" if p["new"] else "",
               "Overall": _chip(p["response"]), "Rule": ui.esc(p["rule"])} for p in tps],
             empty="No scan after the baseline yet.")
    st.markdown("#### Best overall response")
    for c in runs:
        best = response.best_overall(file, course=c["course"])
        if best["response"] is None:
            continue
        st.markdown(f"**Course {c['course']}**")
        for label, b in (("With confirmation", best["confirmed"]),
                         ("Without confirmation", best["unconfirmed"])):
            st.markdown(f"{label}: {_chip(b['response'])} {ui.esc(b['rule'])}")
        st.caption(f"Computed from recorded measurements, not a radiologist's read. Stable "
                   f"disease minimum: {best['min_stable_days']:g} days from "
                   f"{ui.esc(best['start_basis'])}")
    st.caption(f"Stable disease minimum: {ui.source(response.MIN_STABLE_SOURCE)} · "
               f"Confirmation: {ui.source(response.CONFIRM_SOURCE)}")
    rows = response.spider(file)
    st.markdown("#### Change from the baseline")
    if len(rows) > 1:
        df = pd.DataFrame(rows)
        line = alt.Chart(df).mark_line(point=True).encode(
            x=alt.X("day:Q", title="days from the course's baseline scan"),
            y=alt.Y("pct:Q", title="target sum, % from baseline"),
            color=alt.Color("course:N", title="course"),
            tooltip=["course", "date", "pct", "response"])
        refs = alt.Chart(pd.DataFrame({"y": [20, -30]})).mark_rule(
            strokeDash=[4, 3], color="#9aa1ad").encode(y="y:Q")
        st.altair_chart(alt.layer(refs, line), width="stretch")
        st.caption("Dashed lines at +20% and -30%. Progression is judged against the nadir, so "
                   "it can come before the line crosses +20%.")
    else:
        st.caption("No complete time point to draw yet.")
    st.markdown("#### Lesions at each scan")
    for p in points:
        with st.expander(ui.esc(f"{show_date(file, p['date'])} · "
                                f"{len(p['lesions'])} lesions")):
            st.caption("Entries " + " ".join(ui.code(i) for i in p["entry_ids"]))
            ui.table([{"Lesion": ui.esc(x["id"]), "Site": ui.esc(x["site"]),
                       "Role": ui.esc(x["role"]), "Node": "yes" if x["node"] else "",
                       "mm": _mm(x["mm"]), "State": ui.esc(x["state"])} for x in p["lesions"]])
    st.markdown("#### Checks against the criteria")
    found = response.checks(file)
    if found:
        st.markdown("\n".join(f"- {ui.esc(c)}" for c in found))
    else:
        st.caption("The record meets the criteria's checks the kit can make.")
    ui.bottom(file, wb)
