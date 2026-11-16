"""Sequencing: each variant across samples, its allele fraction over time, and the samples."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import by_date, day_of, show_date
from tumorkit.workbench import sequencing


def _vafs(v: dict) -> str:
    return " → ".join("not given" if x is None else f"{x:.2f}" for x in v["vafs"])


def _chart(file, rows: list[dict]):
    df = pd.DataFrame(rows)
    df["points"] = df.groupby("variant")["vaf"].transform("size")
    x = (alt.X("day:Q", title="day") if file.dates == "relative"
         else alt.X("date:T", title=None, axis=alt.Axis(format="%b %Y", labelAngle=0)))
    base = alt.Chart(df).encode(
        x=x, y=alt.Y("vaf:Q", title="allele fraction", scale=alt.Scale(domain=[0, 1])),
        color=alt.Color("variant:N", scale=alt.Scale(scheme="tableau10"),
                        legend=alt.Legend(orient="right", title=None)),
        tooltip=["variant", "sample", "when", alt.Tooltip("vaf:Q", format=".2f")])
    lines = base.mark_line(point=alt.OverlayMarkDef(size=55))
    # a variant seen in one sample has no line: a ring keeps it visible over the others' points
    rings = base.transform_filter("datum.points == 1").mark_point(
        size=220, filled=False, strokeWidth=2.5, opacity=1)
    return ((lines + rings).properties(height=200)
            .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3")
            .configure_view(stroke="#e6e9ee"))


def render(file, store) -> None:
    wb = ui.top(file, "sequencing", "Variants across the sequenced samples: first and last seen, "
                                    "the allele fraction in each, and variants first seen after "
                                    "the first sample.")
    samples = by_date(e for e in file.active if e.kind == "sequencing")
    if not samples:
        st.info("No sequencing in this file. Import a VCF or a MAF on Import.")
        ui.bottom(file, wb)
        return
    found = sequencing.variants(file)
    st.markdown("#### Variants")
    ui.table([{"Gene": ui.code(v["gene"]), "Change": ui.code(v["change"]),
               "Consequence": ui.esc(v["consequence"].replace("_", " ")),
               "Seen in": f"{len(v['samples'])} of {len(samples)}",
               "First seen": ui.code(show_date(file, v["first_seen"])),
               "Last seen": ui.code(show_date(file, v["last_seen"])),
               "Allele fraction": ui.esc(_vafs(v))} for v in found], empty="No variants kept.")
    points = [{"variant": f"{v['gene']} {v['change']}", "sample": s, "date": e.date,
               "when": show_date(file, e.date), "day": day_of(file, e.date), "vaf": x}
              for v in found
              for s, x, i in zip(v["samples"], v["vafs"], v["entry_ids"], strict=True)
              for e in [file.entry(i)] if x is not None and e.date]
    if points:
        st.altair_chart(_chart(file, points), width="stretch")
        st.caption(f"{ui.evidence('observed')} allele fractions as each file reported them; "
                   "samples of different kinds (tissue, plasma) are not directly comparable.")
    st.markdown("#### Samples")
    ui.table([{"Sample": ui.code(e.details.get("sample") or e.name),
               "Date": ui.code(show_date(file, e.date)),
               "Assay": ui.esc(e.details.get("assay") or ""),
               "Panel": ui.esc(", ".join(e.details["panel"]) if e.details.get("panel")
                               else "any gene"),
               "Variants kept": len(e.details.get("variants", [])),
               "Records not kept": e.details.get("rejected", 0),
               "From": ui.esc(e.source)} for e in samples])
    ui.bottom(file, wb)
