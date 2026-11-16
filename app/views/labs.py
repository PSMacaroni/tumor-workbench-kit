"""Labs: each analyte's values over time against its reference interval, and every value as
the file gave it and as it is stored."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import day_of, show_date
from tumorkit.workbench import labs

FLAGS = {"in range": "#5c6b80", "high": "#b45309", "low": "#6d28d9", "no interval": "#8a919c"}


def _interval(p: dict) -> str:
    low, high = p["low"], p["high"]
    if low is None and high is None:
        return "none given"
    if low is not None and high is not None:
        return f"{low:g} to {high:g}"
    return f"below {high:g}" if high is not None else f"above {low:g}"


def _rows(file) -> list[dict]:
    out = []
    for analyte, points in labs.series(file).items():
        for p in points:
            e = file.entry(p["entry_id"])
            cite = f" ({p['ref_cite']})" if p["ref_cite"] else ""
            out.append({
                "Date": show_date(file, p["date"]), "Analyte": analyte, "Value": p["value"],
                "Unit": p["unit"], "As reported": e.details.get("reported", ""),
                "Flag": p["flag"], "Reference": _interval(p),
                "Reference from": (p["ref_source"] or "not stated") + cite,
                "series": f"{analyte} ({p['unit']})" if p["unit"] else analyte,
                "date": p["date"], "low": p["low"], "high": p["high"], "entry": p["entry_id"]})
    return out


def _chart(df: pd.DataFrame, relative: bool):
    """One small chart per analyte and unit, so values in different units never share a line."""
    x = (alt.X("day:Q", title="day") if relative
         else alt.X("date:T", title=None, axis=alt.Axis(format="%b %Y", labelAngle=0)))
    base = alt.Chart().encode(x)
    line = base.mark_line(color="#9aa1ad").encode(
        y=alt.Y("Value:Q", title=None, scale=alt.Scale(zero=False)))
    dots = base.mark_circle(size=55, opacity=1).encode(
        y="Value:Q",
        color=alt.Color("Flag:N", scale=alt.Scale(domain=list(FLAGS), range=list(FLAGS.values())),
                        legend=alt.Legend(orient="top", title=None)),
        tooltip=["Date", "Analyte", "Value", "Unit", "As reported", "Flag", "Reference"])
    # the interval as horizontal rules: no x, so each spans the chart
    high, low = (alt.Chart().mark_rule(strokeDash=[4, 3], color="#9aa1ad")
                 .encode(y=f"{k}:Q").transform_filter(f"isValid(datum.{k})")
                 for k in ("high", "low"))
    return (alt.layer(high, low, line, dots, data=df)
            .properties(width=255, height=120)
            .facet(facet=alt.Facet("series:N", title=None, header=alt.Header(
                labelFontSize=12, labelFontWeight=600, labelAnchor="start")), columns=3)
            .resolve_scale(y="independent")
            .configure_view(stroke="#e6e9ee")
            .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3"))


def render(file, store) -> None:
    wb = ui.top(file, "labs", "Lab values over time, the latest against its reference interval, "
                              "and the rise rules that apply to this cancer.")
    if not labs.rise_rules_for(file.cancer):
        st.caption(ui.esc(f"No rise rule with a published source is shipped for {file.cancer} "
                          "cancer; values are compared with their interval only."))
    rows = _rows(file)
    if not rows:
        st.info("No lab results in this file. Import a lab CSV or type a value on Import.")
        ui.bottom(file, wb)
        return
    df = pd.DataFrame(rows)
    dated = df[df["date"].notna()].copy()
    if file.dates == "relative":
        dated["day"] = [day_of(file, d) for d in dated["date"]]
    st.markdown("#### Values over time")
    if len(dated):
        st.altair_chart(_chart(dated, file.dates == "relative"))
    undated = len(df) - len(dated)
    st.caption("One chart per analyte and unit. Dashed lines: the reference interval. "
               "Values are stored in one unit per analyte; the table keeps each as reported."
               + (f" {undated} undated values are in the table only." if undated else ""))
    st.markdown("#### All values")
    st.dataframe(df[["Date", "Analyte", "Value", "Unit", "As reported", "Flag", "Reference",
                     "Reference from"]], hide_index=True, width="stretch",
                 # every row up to 25; a longer list scrolls inside its box
                 row_height=32, height=32 * (min(len(df), 25) + 1) + 3,
                 column_config={"Value": st.column_config.NumberColumn(format="%g",
                                                                      width="small"),
                                "Analyte": st.column_config.TextColumn(width="medium"),
                                "Reference from": st.column_config.TextColumn(width="large"),
                                "Date": st.column_config.TextColumn(width=100),
                                "As reported": st.column_config.TextColumn(width=110),
                                **{c: st.column_config.TextColumn(width="small")
                                   for c in ("Unit", "Flag")}})
    st.caption(f"{ui.evidence('observed')} each value as measured; the flag compares it with the "
               "interval in the Reference column.")
    ui.bottom(file, wb)
