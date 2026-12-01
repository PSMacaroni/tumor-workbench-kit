"""Labs: each analyte's values over time against its reference interval, the patient's own range,
the treatment windows and the CTCAE grades; the kinetics, the grades and the eGFR as tables; and
every value as the file gave it and as it is stored, with a search and a CSV download."""

from __future__ import annotations

import re

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit.model import day_of, show_date
from tumorkit.workbench import labs, labs_kinetics, labs_markers

FLAGS = {"in range": "#5c6b80", "high": "#b45309", "low": "#6d28d9", "no interval": "#8a919c"}
BANDS = {"reference interval": "#5c6b80", "own range before treatment": "#2563eb"}
WINDOW = "#0f766e"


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


def _x(file, d: str):
    """A date as the chart's x: the day number in a relative file, else the date."""
    return day_of(file, d) if file.dates == "relative" else d


def _detail(file, points: list[dict], band: dict | None, windows: list[dict],
            graded: dict[str, int]):
    """One analyte in one unit: the reference interval and the patient's own range as bands,
    the treatment windows shaded, the values by flag and each grade written above its value."""
    relative = file.dates == "relative"
    kind = "Q" if relative else "T"
    unit = points[-1]["unit"] or "no unit"
    x = alt.X(f"x:{kind}", title="day" if relative else None,
              axis=alt.Axis() if relative else alt.Axis(format="%b %Y", labelAngle=0))
    df = pd.DataFrame([{"x": _x(file, p["date"]), "Value": p["value"], "Unit": unit,
                        "Flag": p["flag"], "Date": show_date(file, p["date"]),
                        "Reference": _interval(p),
                        "Grade": f"G{graded[p['entry_id']]}" if p["entry_id"] in graded else ""}
                       for p in points])
    last = points[-1]
    bands = []
    if last["high"] is not None:  # a one-sided interval "below 30" is drawn from zero
        bands.append({"low": last["low"] if last["low"] is not None else 0,
                      "high": last["high"], "Band": "reference interval", "Unit": unit})
    if band:
        bands.append({"low": band["low"], "high": band["high"],
                      "Band": "own range before treatment", "Unit": unit})
    layers = []
    if bands:  # bands across the chart (no x); the legend names only the bands drawn
        drawn = [b["Band"] for b in bands]
        layers.append(alt.Chart(pd.DataFrame(bands)).mark_rect(opacity=0.15).encode(
            y="low:Q", y2="high:Q", tooltip=["Band", "low", "high", "Unit"],
            color=alt.Color("Band:N", scale=alt.Scale(domain=drawn,
                                                      range=[BANDS[b] for b in drawn]),
                            legend=alt.Legend(orient="top", title=None))))
    if last["high"] is None and last["low"] is not None:
        layers.append(alt.Chart(pd.DataFrame([{"low": last["low"]}]))
                      .mark_rule(strokeDash=[4, 3], color=BANDS["reference interval"])
                      .encode(y="low:Q"))
    first_day, last_day = points[0]["date"], points[-1]["date"]
    shaded = []
    for w in windows:  # clipped to this analyte's dates, so a window never stretches the axis
        start = max(w["start"], first_day)
        end = last_day if w["end"] == "ongoing" else min(w["end"], last_day)
        if start < end:
            shaded.append({"x": _x(file, start), "x2": _x(file, end), "Treatment": w["name"],
                           "Until": w["end"]})
    if shaded:
        layers.append(alt.Chart(pd.DataFrame(shaded)).mark_rect(opacity=0.08, color=WINDOW)
                      .encode(x=alt.X(f"x:{kind}"), x2="x2", tooltip=["Treatment", "Until"]))
    base = alt.Chart(df).encode(x)
    layers += [
        base.mark_line(color="#9aa1ad").encode(y=alt.Y("Value:Q", title=unit,
                                                       scale=alt.Scale(zero=False))),
        base.mark_circle(size=60, opacity=1).encode(
            y="Value:Q", color=alt.Color("Flag:N", scale=alt.Scale(
                domain=list(FLAGS), range=list(FLAGS.values())), legend=None),
            tooltip=["Date", "Value", "Unit", "Flag", "Reference", "Grade"]),
        base.mark_text(dy=-12, fontSize=11, fontWeight=600, color="#991b1b")
        .encode(y="Value:Q", text="Grade:N")]
    return (alt.layer(*layers).resolve_scale(color="independent").properties(height=170)
            .configure_view(stroke="#e6e9ee")
            .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3"))


def _kinetics_rows(file, kin: dict) -> list[dict]:
    out = []
    for analyte, k in kin.items():
        if "first" not in k:   # no summary: the reason is in why_no_fit
            out.append({"Analyte": ui.esc(analyte), "Fit": ui.esc(k["why_no_fit"])})
            continue
        fit = k["fit"]
        time, ci, rate, level = "", "", "", False
        if fit:
            pct = labs.per_30_days(fit["slope_per_day"])
            rate = "beyond range" if pct is None else f"{pct:+.1f}%"
            level = pct is not None and abs(pct) < labs.LEVEL_PCT  # "held level", as the caption
        if fit and fit["slope_per_day"] and not level:
            name = "doubling" if fit["slope_per_day"] > 0 else "half-life"
            a, b = fit["time_ci"]
            time = f"{name} {labs.days_text(fit['doubling_days'] or fit['half_life_days'])}"
            ci = (f"{labs.days_text(a)} to {labs.days_text(b)}" if b is not None
                  else f"{labs.days_text(a)} or more")
        nadir, peak = k["nadir"], k["peak"]
        out.append({
            "Analyte": ui.esc(analyte), "Unit": ui.esc(k["unit"]), "Values": ui.code(k["n"]),
            "First": ui.code(f"{k['first']['value']:g}"),
            "Latest": ui.code(f"{k['latest']['value']:g}"),
            "Change": ui.code(f"{k['change']:+g}"),
            "Nadir": ui.esc(f"{nadir['value']:g} on {show_date(file, nadir['date'])}"),
            "Peak": ui.esc(f"{peak['value']:g} on {show_date(file, peak['date'])}"),
            "From nadir": ui.code(f"{k['from_nadir_pct']:+.0f}%") if k["from_nadir_pct"]
            is not None else "",
            "Rate per 30 days": ui.code(rate) if rate else "",
            "Doubling or half-life": ui.esc(time), "95% interval": ui.esc(ci),
            "Fit": ui.esc("; ".join(x for x in (
                f"{fit['n']} values over {fit['days']} days" if fit else k["why_no_fit"],
                k["left_out"], k["split"]) if x))})
    return out


def _grade_rows(file, grades: list[dict]) -> list[dict]:
    """Each graded value, and each ungraded one whose limits were the wider of both sexes (the
    patient's own limits might grade it), so none drops out without a word."""
    out = []
    for r in grades:
        g = r["grade"]
        if not g or not (g["grade"] or r["interval_note"] == labs.WIDER_INTERVAL):
            continue
        out.append({
            "Date": ui.code(show_date(file, r["point"]["date"])), "Analyte": ui.esc(r["analyte"]),
            "Value": ui.esc(f"{r['point']['value']:g} {r['point']['unit']}"),
            "Grade": ui.chip(f"grade {g['grade']}", "red" if g["grade"] >= labs.GRADE_ALERT
                             else "orange") if g["grade"] else ui.chip("no grade"),
            "Rule": ui.esc(g["rule"] if g["grade"] else g["reason"]),
            "Baseline": ui.esc(f"{r['baseline']['value']:g} on "
                               f"{show_date(file, r['baseline']['date'])}")
            if r["baseline"] else "", "Source": ui.source(g["source"])})
    return out


def _window_rows(file, windows: list[dict], analytes: list[str]) -> list[dict]:
    def at(p):
        return f"{p['value']:g} on {show_date(file, p['date'])}" if p else ""

    starts, _why = labs_kinetics.line_starts(file)
    out = []
    for w in windows:
        running = [s for s in starts if s <= w["start"]]
        line = ("" if w["start"] in starts else
                f"within the line from {show_date(file, running[-1])}" if running
                else "no line of therapy had started")
        for analyte, r in w["analytes"].items():
            if analyte in analytes and (r["baseline"] or r["nadir"] or r["after"]):
                out.append({"Treatment": ui.esc(w["name"]),
                            "Line of therapy": ui.esc(line),
                            "From": ui.code(show_date(file, w["start"])),
                            "To": ui.code(w["end"] if w["end"] == "ongoing"
                                          else show_date(file, w["end"])),
                            "Analyte": ui.esc(analyte),
                            "Baseline": ui.esc(at(r["baseline"]) or r["baseline_note"]),
                            "Nadir on treatment": ui.esc(at(r["nadir"])),
                            "First after": ui.esc(at(r["after"]) or r["after_note"])})
    return out


STATUS_COLOR = {"met and confirmed": "red", "met, not confirmed": "orange", "met": "orange",
                "not met": "gray", "cannot be assessed": "gray"}
CATEGORY_COLOR = {"optimal": "green", "warning": "orange", "failure": "red"}


def _marker_rows(file, rows: list[dict]) -> list[dict]:
    """Each assessed marker rule: its status, reference, reason and what it still asks."""
    out = []
    for r in rows:
        rule, ref = r["rule"], r["reference"]
        status = (ui.chip(r["category"], CATEGORY_COLOR.get(r["category"], "gray"))
                  if r["category"] else ui.chip(r["status"], STATUS_COLOR.get(r["status"], "gray")))
        out.append({
            "Rule": ui.esc(rule.name), "Analyte": ui.esc(r["analyte"]), "Status": status,
            "Line from": ui.code(show_date(file, r["start"])) if r["start"] else "",
            "Reference": ui.esc(f"{ref['value']:.4g} {ref['unit']} on "
                                f"{show_date(file, ref['date'])}") if ref else "",
            "Event date": ui.code(show_date(file, r["event_date"])) if r["event_date"] else "",
            "Lowest vs baseline": ui.code(f"{r['lowest_pct']:+.0f}%")
            if r["lowest_pct"] is not None else "",
            "Why": ui.esc(r["reason"]), "The rule asks": ui.esc(rule.asks),
            "Read in": ui.esc(rule.read_in), "Source": ui.source(rule.source)})
    if not any(r["start"] for r in rows):  # EGTM alone counts from no line: no empty column
        out = [{k: v for k, v in x.items() if k != "Line from"} for x in out]
    return out


def _markers(file, analytes: list[str]) -> None:
    """The marker rules of the file's cancer, and the PSA doubling-time inputs."""
    st.markdown("#### Marker rules")
    if not labs_markers.rules_for(file.cancer):
        covered = "; ".join(f"{r.name} ({r.cancers[0]})" for r in labs_markers.RULES)
        st.caption(ui.esc(f"No marker rule is shipped for {file.cancer} cancer: each rule applies "
                          f"only to the cancers its source covers ({covered})."))
        return
    rows = [r for r in labs_markers.assess(file)
            if r["analyte"] in analytes or r["analyte"] not in labs.series(file)]
    ui.table(_marker_rows(file, rows), empty="No marker rule matches this search.")
    lines = any(r.reference != "previous" for r in labs_markers.rules_for(file.cancer))
    start = ("The rows count from the lines of therapy (as the Treatment workbench reconstructs "
             "them, a drug given alongside starting none), not from the treatment windows below. "
             "Line from: the start of the line the rule counts from; an earlier line is listed "
             f"when it holds values. {ui.source(labs_markers.START_SOURCE)}" if lines else
             "The rule here compares the latest two dated values and counts from no line of "
             "therapy.")
    st.caption(f"{ui.evidence('observed')} recorded values against a published marker rule, for "
               "clinician review. A marker rule is not a radiological finding. Reference: the "
               "value the rule compares with (the previous value, the nadir, the baseline or the "
               "upper limit). Event date: the first value that meets the rule. Met: one value "
               f"meets criteria that state no confirmation. {start}")
    d = labs_markers.doubling_inputs(file)
    if d is None:
        return
    st.markdown("**PSA doubling time inputs (PCWG3)**")
    if d["meets"]:
        fit = d["fit"]
        line = ui.evidence("observed") + " " + ui.esc(
            f"{len(d['values'])} consecutive values of at least 0.2 ng/mL over {d['days']} days "
            "meet PCWG3's inputs.")
        if fit and fit["doubling_days"]:
            a, b = fit["time_ci"]
            upper = labs.days_text(b) if b is not None else "no upper bound"
            line += f" {ui.evidence('model inference')} " + ui.esc(
                f"Doubling time {labs.days_text(fit['doubling_days'])} (95% interval "
                f"{labs.days_text(a)} to {upper}), {labs_kinetics.FIT_METHOD}.")
        st.markdown(line)
    else:
        st.caption(ui.esc(f"The inputs do not meet PCWG3's: {d['reason']}."))
    st.caption(ui.esc(f"{d['asks']}; {d['note']}.") + f" {ui.source(d['source'])}")


def _csv_safe(v):
    """A text cell that a spreadsheet would read as a formula gets a leading quote."""
    return f"'{v}" if isinstance(v, str) and v[:1] in ("=", "+", "-", "@", "\t", "\r") else v


def _matches(query: str, analyte: str) -> bool:
    return query.casefold() in analyte.casefold()


def render(file, store) -> None:
    wb = ui.top(file, "labs", "Lab values over time, the latest against its reference interval, "
                              "and the marker rules that apply to this cancer.")
    if not labs_markers.rules_for(file.cancer):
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

    query = st.text_input("Find an analyte", key="labs-search", max_chars=60,
                          placeholder="part of a name, such as CA 15 or creat").strip()
    analytes = [a for a in labs.series(file) if _matches(query, a)]
    if query and not analytes:
        st.caption(ui.esc(f"No analyte in this file matches {query[:40]!r}."))
    kin = labs.kinetics(file)
    windows = labs_kinetics.windows(file)
    first = min((w["start"] for w in windows), default=None)
    grades = labs.grades(file)
    graded = {r["point"]["entry_id"]: r["grade"]["grade"] for r in grades
              if r["grade"] and r["grade"]["grade"]}

    st.markdown("#### Each analyte")
    for analyte in analytes:
        points = kin.get(analyte, {}).get("points") or []
        if not points:
            continue
        band = labs_kinetics.baseline_band(points, before=first) if first else None
        st.markdown(f"**{ui.esc(analyte)}** ({ui.esc(points[-1]['unit'] or 'no unit')})")
        st.altair_chart(_detail(file, points, band, windows, graded))
        k = kin[analyte]
        note = (labs.kinetics_text(file, analyte, k["fit"]) if k["fit"]
                else k["why_no_fit"][:1].upper() + k["why_no_fit"][1:] + ".")
        own = (f" Own range before treatment: median {band['median']:g}, {band['low']:g} to "
               f"{band['high']:g} ({band['n']} values)." if band else "")
        st.caption(f"{ui.evidence('model inference') if k['fit'] else ''} {ui.esc(note + own)} "
                   + ui.esc(k["split"]))
    st.caption("Bands: the reference interval (gray, from zero when only an upper limit is "
               "given) and the patient's own range (blue), the median, lowest and highest of at "
               "least 3 values before the first treatment. Shaded green: treatment windows, cut "
               "to the analyte's dates. G1 to G4: CTCAE v5.0 grades. "
               f"{ui.source(labs_kinetics.BAND_SOURCE)}")

    st.markdown("#### Kinetics")
    ui.table(_kinetics_rows(file, {a: k for a, k in kin.items() if a in analytes}),
             empty="No dated values.")
    st.caption(f"{ui.evidence('model inference')} {ui.esc(labs_kinetics.FIT_METHOD)}, with a 95% "
               "interval from the fit; it describes these values and predicts nothing, and no "
               f"alert comes from it. {ui.source(labs_kinetics.FIT_SOURCE)}")

    _markers(file, analytes)

    st.markdown("#### Treatment windows")
    ui.table(_window_rows(file, windows, analytes), empty="No dated treatment with a value "
                                                         "around it in this file.")
    st.caption("A window opens at each treatment entry's start, drugs given alongside included, "
               "and these windows give the CTCAE grade baselines; the marker rules count from "
               "the lines of therapy instead, and Line of therapy names the line running when a "
               f"window's start is not a line's start. {ui.source(labs_kinetics.BASELINE_SOURCE)}")

    st.markdown("#### CTCAE v5.0 grades")
    ui.table(_grade_rows(file, [r for r in grades if r["analyte"] in analytes]),
             empty="No value in a CTCAE grade band.")
    st.caption(f"{ui.evidence('observed')} each value against the NCI's published grade, for "
               "clinician review: a grade says how far a value is from its limits, not what "
               f"caused it, and is not dose advice. When an analyte's latest value is grade "
               f"{labs.GRADE_ALERT} or higher it is listed under Look here first (the kit's "
               "choice, not CTCAE's).")

    st.markdown("#### Kidney function")
    k = labs.kidney(file)
    if k["result"]:
        e, p = k["result"], k["point"]
        st.markdown(f"{ui.evidence('model inference')} eGFR **{e['value']:.0f}** "
                    f"{ui.esc(e['unit'])} from creatinine {e['creatinine_mg_dl']:g} mg/dL on "
                    f"{ui.code(show_date(file, p['date']))}, age about {e['age']:g} (from the "
                    f"birth year), {ui.esc(e['sex'])}.")
        st.caption(f"{ui.esc(e['uncertainty_note'])}. {ui.source(e['source'])}. Shown as a "
                   "value with its source, not dose advice.")
    else:
        st.caption(ui.esc(f"No eGFR: {k['reason']}."))

    st.markdown("#### All values")
    cols = ["Date", "Analyte", "Value", "Unit", "As reported", "Flag", "Reference",
            "Reference from"]
    shown = df[[_matches(query, a) for a in df["Analyte"]]][cols]
    st.dataframe(shown, hide_index=True, width="stretch",
                 # every row up to 25; a longer list scrolls inside its box
                 row_height=32, height=32 * (min(len(shown), 25) + 1) + 3,
                 column_config={"Value": st.column_config.NumberColumn(format="%g",
                                                                      width="small"),
                                "Analyte": st.column_config.TextColumn(width="medium"),
                                "Reference from": st.column_config.TextColumn(width="large"),
                                "Date": st.column_config.TextColumn(width=100),
                                "As reported": st.column_config.TextColumn(width=110),
                                **{c: st.column_config.TextColumn(width="small")
                                   for c in ("Unit", "Flag")}})
    st.download_button("Download this table (CSV)", shown.map(_csv_safe).to_csv(index=False),
                       file_name=re.sub(r"[^A-Za-z0-9_-]", "_", file.id)[:60] + "-labs.csv",
                       mime="text/csv", key="labs-csv")
    st.caption(f"{ui.evidence('observed')} each value as measured; the flag compares it with the "
               "interval in the Reference column.")
    gone = labs.left_out(file)
    if gone:
        st.caption(ui.esc(f"{len(gone)} lab entries were left out or compared without a limit: "
                          + "; ".join(f"{x['entry_id']}: {x['reason']}" for x in gone[:10])
                          + ("; ..." if len(gone) > 10 else "") + "."))
    ui.bottom(file, wb)
