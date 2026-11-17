"""Treatment: one patient's lines of therapy as a swimmer chart, the lines and how each was
decided, the time on treatment and to the next treatment, and the rules with their sources."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import treatment

SHAPES = {"event": "diamond", "response": "circle", "marker": "triangle-up"}
ABOUT = ("The lines of therapy in this file, how long each ran and what ended it, as the "
         "record states them or as a rule reconstructs them. It describes the record; it "
         "does not suggest a treatment.")


def _chart(file, data: dict) -> None:
    """Bars of the lines on one time axis, the marks on the line running at their date."""
    relative = file.dates == "relative"
    x, x2 = ("start_day:Q", "end_day:Q") if relative else ("start:T", "end:T")
    title = "day" if relative else "date"
    bars = pd.DataFrame([{
        **b, "drugs": ", ".join(b["drugs"]), "stopped": ", ".join(b["stopped_for"]),
        "from": show_date(file, b["start"]),
        "stop": treatment.NO_STOP if b["ongoing"] else show_date(file, b["end"]),
        "drawn_to": show_date(file, b["end"]) + (", the file's last dated entry"
                                                 if b["ongoing"] else "")}
        for b in data["bars"]])
    order = list(bars["label"]) + ["Off treatment"]
    tips = [alt.Tooltip("label:N", title="line"), "drugs", alt.Tooltip("from:N", title="start"),
            alt.Tooltip("stop:N", title="stop"), alt.Tooltip("drawn_to:N", title="bar drawn to"),
            alt.Tooltip("stopped:N", title="stopped for"), "how", "evidence"]
    layers = [alt.Chart(bars).mark_bar(height=18).encode(
        x=alt.X(x, title=title, scale=alt.Scale(zero=False)), x2=x2,
        y=alt.Y("label:N", title=None, sort=order),
        color=alt.Color("drugs:N", title="drugs"), tooltip=tips)]
    ongoing = bars[bars["ongoing"]]
    if not ongoing.empty:
        layers.append(alt.Chart(ongoing).mark_point(shape="triangle-right", filled=True, size=120,
                                                    color="#1f2937").encode(
            x=alt.X("end_day:Q" if relative else "end:T"), y=alt.Y("label:N", sort=order)))
    if data["marks"]:
        marks = pd.DataFrame([{**m, "line": m["on_line"] or "Off treatment",
                               "x": m["day"] if relative else m["date"]}
                              for m in data["marks"]])
        layers.append(alt.Chart(marks).mark_point(filled=True, size=90, color="#b45309").encode(
            x=alt.X("x:Q" if relative else "x:T"), y=alt.Y("line:N", sort=order),
            shape=alt.Shape("kind:N", title="mark",
                            scale=alt.Scale(domain=list(SHAPES), range=list(SHAPES.values()))),
            tooltip=["kind", "date", "label"]))
    st.altair_chart(alt.layer(*layers), width="stretch")
    st.caption("A bar is a line of therapy, coloured by its drugs. A triangle at its end means no "
               "stop date is recorded: the bar is drawn to the file's last dated entry, so the "
               "true time on treatment may be shorter or longer. Marks: events with a type, "
               "response time points and raised marker alerts. A response mark's course number "
               "is the response workbench's own (a course breaks at progression or at a higher "
               "stated line), so it can differ from the line numbers here.")


def _day(file, d) -> str:
    return ui.code(show_date(file, d)) if d and d != treatment.NO_STOP else ui.esc(d or "")


def render(file, store) -> None:
    wb = treatment.WORKBENCH  # not through ui.top: it reads the registry's list of workbenches
    ui.header(file, wb.title)
    st.markdown(f"{ui.esc(ABOUT)} {ui.chip(wb.status)}")
    if not treatment.courses(file):
        st.info("No treatment in this file. Import a timeline CSV on Import.")
        ui.bottom(file, wb)
        return
    lines = treatment.lines(file)
    if lines and lines[0]["note"]:
        st.caption(ui.esc(lines[0]["note"]))
    st.markdown("#### Swimmer")
    data = treatment.swimmer(file)
    if data["bars"]:
        _chart(file, data)
    else:
        st.caption("No line has a start date to draw." if lines else
                   "No line of therapy to draw: the courses in this file are in no line (see "
                   "Time on treatment).")
    st.markdown("#### Lines of therapy")
    ui.table([{"Line": ui.esc(x["label"]), "Decided": ui.evidence(x["evidence"]) + " "
               + ui.esc(x["how"]), "Drugs": ui.esc(", ".join(x["drugs"])),
               "Start": _day(file, x["start"]), "End": _day(file, x["end"]),
               "Stopped for": ui.esc(", ".join(x["stopped_for"])),
               "Courses": " ".join(ui.code(c["id"]) for c in x["courses"]),
               "Drugs from": ui.esc(", ".join(x["drugs_from"])),
               "Why": ui.esc("; ".join(x["reasons"])),
               "Uncertainty": ui.esc(x["uncertainty_note"])} for x in lines])
    st.markdown("#### Time on treatment")
    ui.table([{"Line": ui.esc(r["label"]), "Days on treatment": "" if r["days_on_treatment"] is
               None else f"{r['days_on_treatment']}" + (" (no stop date recorded)" if r["ongoing"]
                                                  else ""),
               "Days to next treatment": "open" if r["days_to_next"] is None else
               f"{r['days_to_next']} (to {ui.esc(r['next'])})",
               "Courses": " ".join(ui.code(i) for i in r["course_ids"]),
               "Notes": ui.esc("; ".join(r["reasons"]))} for r in treatment.durations(file)])
    st.caption("Arithmetic on the recorded dates. Time to next treatment runs from a line's start "
               "to the next line's start.")
    ui.bottom(file, wb)
