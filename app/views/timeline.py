"""Timeline: the file's entries in three lanes, its versions, and what changed between two."""

from __future__ import annotations

import html
import re

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit import compare, model, timeline
from tumorkit.model import day_of, show_date

LANES = ("Tests", "Treatment", "Events")
# entry kinds in calm blues, greens, purples and greys, in the order of model.KINDS: red and
# orange are kept for flags. A kind beyond the palette is drawn in NEUTRAL.
PALETTE = ("#4e79a7", "#59a14f", "#8e6bb1", "#2f9e9e", "#b07aa1", "#3b5b8c", "#7f8c99",
           "#3f4650", "#a0a7b1", "#5d7a6b", "#6c7fb8")
NEUTRAL = "#c4c9d0"
COLORS = dict(zip(model.KINDS, PALETTE, strict=False))


def color(kind: str) -> str:
    return COLORS.get(kind, NEUTRAL)


def _chart(file, rows: list[dict]):
    relative = file.dates == "relative"
    last = max(r["date"] for r in rows)
    df = pd.DataFrame([{**r, "end": end, "end_day": day_of(file, end),
                        "when": show_date(file, r["date"]),
                        "until": show_date(file, r["end_date"]) if r["end_date"] else ""}
                       for r in rows
                       for end in [r["end_date"] or (last if r["kind"] == "treatment" else None)]])
    x = (alt.X("day:Q", title="day") if relative
         else alt.X("date:T", title=None, axis=alt.Axis(format="%b %Y", labelAngle=0)))
    y = alt.Y("lane:N", title=None, scale=alt.Scale(domain=list(LANES)),
              axis=alt.Axis(labelOverlap=False, labelFontSize=12))
    tip = ["when", "until", "kind", "name", "result", "version"]
    shown = [k for k in model.KINDS if k in set(df["kind"])]  # the legend names this file's kinds
    base = alt.Chart(df).encode(x=x, y=y, tooltip=tip)
    bars = base.transform_filter("datum.kind == 'treatment'").mark_bar(
        height=10, color="#9db6dc").encode(x2="end:T" if not relative else "end_day:Q")
    dots = base.mark_tick(thickness=2, size=18).encode(
        color=alt.Color("kind:N", scale=alt.Scale(domain=shown, range=[color(k) for k in shown]),
                        legend=alt.Legend(orient="top", title=None)))
    return ((bars + dots).properties(height=190)
            .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3")
            .configure_view(stroke="#e6e9ee"))


def _marked(segments) -> str:
    """Segments of ``timeline.inline`` as HTML: removed words struck, added ones marked."""
    out = []
    for kind, text in segments:
        t = re.sub(r"([\\`*_\[\]~$])", r"\\\1", html.escape(text))  # HTML, then Markdown
        out.append(f"<ins>{t}</ins>" if kind == "added" else f"<del>{t}</del>"
                   if kind == "removed" else t)
    return f'<span class="tk-diff">{"".join(out)}</span>'


def inline_diff(before: str, after: str, label: str = "", note: str = "",
                whole: bool = False) -> None:
    """An old and a new text as one line, removed words struck and added ones marked; with
    ``whole`` (they share too little for that to read well) both texts in full."""
    if whole:
        body = (_marked([("removed", before)]) + "<br>" + _marked([("added", after)]))
    else:
        body = _marked(timeline.inline(before, after))
    st.markdown(f"{label} {body}{html.escape(note)}", unsafe_allow_html=True)


def _alerts(file, title: str, items) -> None:
    if items:
        st.markdown(title)
        ui.table([{"Alert": ui.esc(x.what), "Evidence": ui.evidence(x.evidence),
                   "Consequence": ui.esc(ui.CONSEQUENCE[x.consequence]),
                   "Threshold": ui.source(x.threshold)} for x in items])


def _then(x: dict, part: str, say=str) -> str:
    """An alert's part as it is now, or "before → now" when it changed."""
    before, after = say(getattr(x["before"], part)), say(getattr(x["after"], part))
    return f"{before} → {after}" if part in x["changed"] else after


def _compare(file) -> None:
    n = len(file.versions)
    if n < 2:
        st.caption("This file has one version; there is nothing to compare yet.")
        return
    label = {v.n: f"version {v.n} · {v.created[:10]} · {v.event}" for v in file.versions}
    a, b = st.columns(2)
    older = a.selectbox("From", list(label), index=n - 2, format_func=label.get, key="diff-a")
    newer = b.selectbox("To", list(label), index=n - 1, format_func=label.get, key="diff-b")
    if older == newer:
        st.caption("Choose two different versions.")
        return
    d = compare.compare(file, older, newer)
    if d["problem"]:
        st.caption(ui.esc(compare.summary_line(d)))
        return
    st.markdown(f"**{ui.esc(compare.summary_line(d))}**")
    st.caption(ui.esc(d["snapshot"]))
    if d["entries_added"]:
        st.markdown("Entries added")
        ui.entries(file, d["entries_added"])
    if d["entries_withdrawn"]:
        st.markdown("Entries withdrawn")
        ui.entries(file, d["entries_withdrawn"])
    for key, title in (("findings_added", "Findings new"), ("findings_removed", "Findings gone")):
        if d[key]:
            st.markdown(title)
            ui.findings(file, d[key], key=key)
    if d["findings_changed"]:
        st.markdown("Findings changed")
        for c in d["findings_changed"]:
            before, after = c["before"], c["after"]
            note = f" Changed: {', '.join(c['changed'])}."
            if "evidence" in c["changed"]:
                note += f" Evidence: {before.evidence} → {after.evidence}."
            if c["beyond_uncertainty"] is not None:
                note += (" Beyond its stated uncertainty." if c["beyond_uncertainty"]
                         else " Within its stated uncertainty.")
            inline_diff(before.text, after.text, ui.evidence(after.evidence), note, c["whole"])
    _alerts(file, "Alerts raised", d["alerts_raised"])
    if d["alerts_reworded"]:
        st.markdown("Alerts changed (still raised)")
        for x in d["alerts_reworded"]:
            if "words" in x["changed"]:
                inline_diff(x["before"].what, x["after"].what, ui.evidence(x["after"].evidence),
                            whole=x["whole"])
        ui.table([{"Alert": ui.esc(x["after"].what),
                   "What changed": ui.esc(", ".join(x["changed"])),
                   "Consequence": ui.esc(_then(x, "consequence", ui.CONSEQUENCE.get)),
                   "Evidence": ui.esc(_then(x, "evidence")),
                   "Trust": ui.esc(_then(x, "trust"))} for x in d["alerts_reworded"]])
    _alerts(file, "Alerts cleared", d["alerts_cleared"])
    if d["cards_changed"]:
        st.markdown("Workbench summaries changed")
        for c in d["cards_changed"]:
            inline_diff(c["before"], c["after"], f"**{ui.esc(c['title'])}**", whole=c["whole"])
    if d["profile_changed"]:
        st.markdown("Profile fields changed")
        ui.table([{"Field": ui.esc(k), "Before": ui.esc(v["before"] or ""),
                   "After": ui.esc(v["after"] or "")} for k, v in d["profile_changed"].items()])


def render(file, store) -> None:
    ui.header(file, "Timeline")
    st.markdown("The file's entries by date in three lanes, every version of the file, and what "
                "changed between two versions.")
    rows = timeline.events(file)
    dated = [r for r in rows if r["date"]]
    st.markdown("#### Lanes")
    if dated:
        st.altair_chart(_chart(file, dated), width="stretch")
    undated = [file.entry(r["entry_id"]) for r in rows if not r["date"]]
    st.caption("A treatment bar runs to its stop date, or to the newest entry while it goes on."
               + (" Entries with no date cannot be placed on it; they are listed below."
                  if undated else ""))
    if undated:
        st.markdown(f"#### No date ({len(undated)})")
        ui.entries(file, undated)
    st.markdown("#### Compare two versions")
    _compare(file)
    st.markdown("#### Versions")
    ui.table([{"Version": v.n, "Created": ui.code(v.created[:16].replace("T", " ")),
               "Event": ui.esc(v.event), "By": ui.esc(v.author),
               "Added": len(v.entry_ids), "Withdrawn": " ".join(ui.code(i) for i in v.withdrawn)}
              for v in reversed(file.versions)])
