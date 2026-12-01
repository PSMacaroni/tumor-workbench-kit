"""Outcomes. With no file open: the curves across every file by a chosen field, with the risk
table, the medians and the log-rank test. With a file open: its endpoints and where each one
comes from. Descriptions of a set of records (``tumorkit.outcomes``), never a prediction."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit import cohort, outcomes
from tumorkit.model import count, show_date

LABEL = {"os": "Overall survival", "pfs": "Progression-free survival"}
GRID = (30, 90, 180, 365, 730, 1825)  # risk-table spacing in days: the first giving <= 8 columns
NOT_HERE = ("A comparison by a field known only after the origin (a response, a later "
            "treatment) is not available on this page. Compared from the origin, one group would "
            "get the time it had to survive to join it (immortal time bias), and the fields here "
            "hold what each file says today, not what was known at a landmark. The kit's library "
            "makes such a comparison with a landmark from a grouping that reads each file as it "
            "stood then (outcomes.compare).")


def cancer(f) -> str:
    """The grouping by the file's cancer (its name is the field's name on the page)."""
    return f.cancer


def _fields(files) -> list[str]:
    """Cancer, then every profile key holding text, a number or yes/no in some file."""
    keys = {k for f in files for k, v in f.profile.items()
            if isinstance(v, (str, int, float, bool))}
    return ["cancer", *sorted(keys - {"cancer"})]


def _num(x) -> str:
    return x if isinstance(x, str) else f"{x:g}"


def _chart(groups) -> alt.LayerChart:
    """Step curves with their 95% bands and a tick at each censoring."""
    steps, ticks = [], []
    for g in groups:
        steps.append({"group": g["group"], "time": 0.0, "survival": 1.0, "lower": 1.0,
                      "upper": 1.0})
        level = 1.0
        for r in g["curve"]:
            ticks += [{"group": g["group"], "time": c, "survival": level}
                      for c in r["censored_at"]]
            steps.append({"group": g["group"], **{k: r[k] for k in
                                                   ("time", "survival", "lower", "upper")}})
            level = r["survival"]
        last = g["curve"][-1]
        ticks += [{"group": g["group"], "time": last["time"], "survival": level}] * (
            last["at_risk"] - last["events"])
    color = alt.Color("group:N", legend=alt.Legend(orient="top", title=None))
    x = alt.X("time:Q", title="days from the origin")
    base = alt.Chart(pd.DataFrame(steps)).encode(x=x, color=color)
    band = base.mark_area(interpolate="step-after", opacity=0.12).encode(y="lower:Q", y2="upper:Q")
    line = base.mark_line(interpolate="step-after").encode(
        y=alt.Y("survival:Q", title="share without the event", scale=alt.Scale(domain=[0, 1])),
        tooltip=["group", "time", alt.Tooltip("survival:Q", format=".3f")])
    layers = [band, line]
    if ticks:
        layers.append(alt.Chart(pd.DataFrame(ticks)).mark_tick(thickness=1, size=9)
                      .encode(x=x, y="survival:Q", color=color))
    return alt.layer(*layers).properties(height=320)


def _risk(groups) -> None:
    end = max(g["curve"][-1]["time"] for g in groups)
    step = next((s for s in GRID if end / s <= 7), GRID[-1])
    times = [k * step for k in range(int(end // step) + 1)]
    rows = []
    for g in groups:
        cells = outcomes.risk_table(g["curve"], times)
        rows.append({"Group": ui.esc(g["group"]),
                     **{f"day {t:g}": ui.esc(f"{c['at_risk']} ({c['events']})")
                        for t, c in zip(times, cells, strict=True)}})
    ui.table(rows)
    st.caption("Number at risk at each day, with the events up to that day in brackets.")


def _test(r) -> None:
    lr = r["logrank"]
    if "reason" in lr:
        st.caption("Log-rank test: " + ui.esc(lr["reason"]) + ".")
        return
    st.markdown(f"Log-rank chi-square {lr['statistic']:.3f} on {lr['df']} "
                f"{'degree' if lr['df'] == 1 else 'degrees'} of freedom, p = {lr['p']:.3g}. "
                + ui.evidence(r["evidence"]))
    ui.table([{"Group": ui.esc(g["group"]), "Patients": ui.esc(g["n"]),
               "Events observed": ui.esc(g["observed"]),
               "Events expected": ui.esc(f"{g['expected']:.2f}")} for g in lr["groups"]])
    st.caption(ui.source(lr["source"]))


def _across(store) -> None:
    st.title("Outcomes")
    st.markdown("Kaplan-Meier curves across every file, by a field, with the risk table, the "
                "medians and the log-rank test. They describe these records and predict nothing "
                "for any patient.")
    files = cohort.load(store)
    skipped = len(store.ids()) - len(files)
    if skipped:
        st.caption(f"{count(skipped, 'file cannot', 'files cannot')} be read and "
                   f"{'is' if skipped == 1 else 'are'} left out.")
    if not files:
        st.caption("No patient files yet.")
        return
    a, b = st.columns(2)
    field = a.selectbox("Group by", _fields(files), key="outcomes-by")
    endpoint = b.radio("Endpoint", list(LABEL), format_func=LABEL.get, horizontal=True,
                       key="outcomes-endpoint")
    after = st.checkbox("This field is known only after the origin (a response, a later "
                        "treatment)", key="outcomes-after")
    if after:
        st.warning(NOT_HERE)
        return
    r = outcomes.compare(files, cancer if field == "cancer" else field, endpoint=endpoint)
    if "reason" in r:
        st.warning(ui.esc(r["reason"]))
        return
    st.markdown(f"{ui.evidence(r['evidence'])} {ui.esc(r['text'])}")
    for g in r["groups"]:
        if g["small"]:
            st.warning(ui.esc(f"{g['group'][:40]}: {count(g['n'], 'patient', 'patients')}, "
                              f"fewer than "
                              f"{outcomes.MIN_GROUP}; its curve and median say little."))
    if any(g["small"] for g in r["groups"]):
        st.caption("Warning threshold: " + ui.source(outcomes.SMALL_GROUP))
    if r["groups"]:
        st.markdown(f"#### {LABEL[endpoint]} by {ui.esc(field)}")
        st.altair_chart(_chart(r["groups"]), width="stretch")
        _risk(r["groups"])
        st.markdown("#### Medians")
        ui.table([{"Group": ui.esc(g["group"]), "Patients": ui.esc(g["n"]),
                   "Events": ui.esc(g["events"]),
                   "Median, days": ui.esc(_num(g["median"]["median"])),
                   "95% interval": ui.esc(f"{_num(g['median']['lower'])} to "
                                          f"{_num(g['median']['upper'])}")}
                  for g in r["groups"]])
        st.markdown("#### Log-rank test")
        _test(r)
    if r["left_out"]:
        st.markdown("#### Files left out")
        ui.table([{"File": ui.code(x["file"]), "Why": ui.esc(x["reason"])}
                  for x in r["left_out"]])
    st.markdown("#### Sources")
    ui.table([{"Method": ui.esc(name), "Source": ui.source(src)}
              for name, src in outcomes.SOURCES.items()])


def _one(file) -> None:
    ui.header(file, "Outcomes")
    ep = outcomes.endpoints(file)
    if "reason" in ep:
        st.warning(ui.esc(f"No endpoints for this file: {ep['reason']}."))
        return
    st.markdown(f"{ui.evidence(ep['evidence'])} {ui.esc(ep['text'])}")
    unclear = {"os": ep["os"].get("reason"), "pfs": ep["pfs"].get("reason")}
    for k, why in unclear.items():
        if why:
            st.warning(ui.esc(f"{LABEL[k]}: the record cannot decide it ({why})."))
    if (ep["origin"]["fallback"] and ep["death"] is None and ep["progression"] is None
            and not any(unclear.values())):
        st.caption("This file records no event with a type (diagnosis, progression, recurrence, "
                   "death, last contact): time counts from its earliest entry and nothing counts "
                   "as an event. A timeline CSV's type column records them.")

    def when(d):
        return ui.code(show_date(file, d)) if d else ""

    rows = [("Origin", ep["origin"], ep["origin"]["how"], None),
            ("Death", ep["death"], "an event of type death", unclear["os"]),
            ("Progression", ep["progression"], "the first event of type progression or "
                                               "recurrence after the origin", unclear["pfs"]),
            ("Last contact", ep["last_contact"], ep["last_contact"]["how"], None)]
    ui.table([{"What": ui.esc(what),
               "Date": when(x["date"]) if x else ("unclear" if problem else "none recorded"),
               "Entry": ui.code(x["entry_id"]) if x else "", "From": ui.esc(problem or how)}
              for what, x, how, problem in rows])
    st.markdown("#### Endpoints")
    ui.table([{"Endpoint": ui.esc(LABEL[k]), "Days": ui.esc(ep[k]["days"]),
               "Status": "event" if ep[k]["event"] else f"censored at {when(ep[k]['censored_at'])}",
               "Entries": " ".join(ui.code(i) for i in ep[k]["entry_ids"]),
               "How": ui.esc(ep[k]["how"])} if not unclear[k] else
              {"Endpoint": ui.esc(LABEL[k]), "Days": "", "Status": "no numbers",
               "Entries": "", "How": ui.esc(f"The record cannot decide it: {unclear[k]}.")}
              for k in ("os", "pfs")])
    st.caption("Rule: " + ui.source(ep["source"]))
    ui.button("Curves across every file", "outcomes-across", view="outcomes")


def render(file, store) -> None:
    """The outcomes page; ``file`` is None when no patient is open."""
    if file is None:
        _across(store)
    else:
        _one(file)
