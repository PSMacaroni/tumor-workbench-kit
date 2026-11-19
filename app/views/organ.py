"""Organ function: kidney function, liver function and the Hy's law laboratory screen per
treatment window, each with its inputs and dates, what is missing, and the rules' sources."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit import scales
from tumorkit.model import show_date
from tumorkit.workbench import labs, organ

ABOUT = ("Kidney and liver function from this file's labs, and each treatment window screened "
         "for the laboratory pattern of a possible Hy's law case. Scores are the published ones, "
         "each with its source; an estimate is labelled model inference.")
REVIEW_HEAD = "For clinician review (a placeholder pairing window, so no alert is raised)"
NOT_ALERTED = ("No alert is raised here: the line below rests on a placeholder window. It is "
               "listed for clinician review.")


def _kidney(file) -> None:
    st.markdown("#### Kidney")
    k = organ.kidney(file)
    if k["egfr"]:
        e, c = k["egfr"], k["category"]
        st.markdown(f"{ui.evidence('model inference')} eGFR **{e['value']:.0f}** "
                    f"{ui.esc(e['unit'])} from creatinine {e['creatinine_mg_dl']:g} mg/dL on "
                    f"{ui.code(show_date(file, k['point']['date']))}, age about {e['age']:g}, "
                    f"{ui.esc(e['sex'])} · KDIGO category {ui.chip(c['group'])}")
        st.caption(ui.esc(f"{e['uncertainty_note']}. {c['about']}") + f" {ui.source(e['source'])}"
                   f" · {ui.source(c['source'])}")
    else:
        st.caption(ui.esc(f"No eGFR: {k['reason']}."))
    if k["trend"]:
        st.markdown(f"{ui.evidence('model inference')} "
                    + ui.esc(labs.kinetics_text(file, "Creatinine", k["trend"])))
    else:
        st.caption(ui.esc(k["trend_why"][:1].upper() + k["trend_why"][1:] + "."))
    ui.table([{"Date": ui.code(show_date(file, p["date"])),
               "Creatinine": ui.esc(f"{p['value']:g} {p['unit']}"), "Entry": ui.code(p["entry_id"])}
              for p in k["points"]], empty="No dated creatinine value.")
    st.caption(ui.esc(f"Missing: {', '.join(k['clearance_missing'])}. {k['clearance_note']}.")
               + f" {ui.source(scales.CG_SOURCE)}")


def _liver(file) -> None:
    st.markdown("#### Liver")
    li = organ.liver(file)
    if li["albi"]:
        r, b, a = li["albi"], li["bilirubin"], li["albumin"]
        st.markdown(f"{ui.evidence('observed')} ALBI **{r['score']:.2f}**, {ui.chip(r['group'])} "
                    + ui.chip("derived in hepatocellular carcinoma", "orange"))
        ui.table([{"Input": "Bilirubin", "As stored": ui.esc(f"{b['value']:g} {b['unit']}"),
                   "In the formula": ui.esc(f"{b['umol_l']:.3g} umol/L"),
                   "Date": ui.code(show_date(file, b["date"])), "Entry": ui.code(b["entry_id"])},
                  {"Input": "Albumin", "As stored": ui.esc(f"{a['value']:g} {a['unit']}"),
                   "In the formula": ui.esc(f"{a['g_l']:.3g} g/L"),
                   "Date": ui.code(show_date(file, a["date"])), "Entry": ui.code(a["entry_id"])}])
        scope = ("" if li["in_scope"] else f" This file is {file.cancer} cancer, outside the "
                 "score's derivation; no alert comes from it.")
        st.caption(ui.esc(r["about"] + scope) + f" {ui.source(r['source'])} · "
                   f"{ui.source(organ.ALBI_DAYS_SOURCE)}")
    else:
        st.caption(ui.esc(f"No ALBI: {li['why']}."))
    if li["unconverted"]:
        st.caption(ui.esc(f"{li['unconverted']} bilirubin or albumin values in a unit the "
                          "reference table does not convert were left out."))
    st.caption(ui.esc(f"{li['child_pugh']}. Missing: {', '.join(li['child_pugh_missing'])}."))


def _edish(rows: list[dict]):
    df = pd.DataFrame(rows)
    dots = alt.Chart(df).mark_circle(size=80, color="#b45309").encode(
        x=alt.X("ALT or AST x ULN:Q", scale=alt.Scale(type="log")),
        y=alt.Y("Bilirubin x ULN:Q", scale=alt.Scale(type="log")),
        tooltip=["Window", "From", "ALT or AST x ULN", "Bilirubin x ULN", "Days apart"])
    lines = [alt.Chart(pd.DataFrame([{"v": 3}])).mark_rule(strokeDash=[4, 3], color="#5c6b80")
             .encode(x="v:Q"),
             alt.Chart(pd.DataFrame([{"v": 2}])).mark_rule(strokeDash=[4, 3], color="#5c6b80")
             .encode(y="v:Q")]
    return alt.layer(*lines, dots).properties(height=260).configure_view(stroke="#e6e9ee")


def _injury(file) -> None:
    st.markdown("#### Hy's law laboratory screen")
    windows = organ.liver_injury(file)
    if not windows:
        st.caption("No dated treatment in this file, so no window to screen.")
        return

    def at(p):
        return ui.esc(f"{p['x']:.1f} x on {show_date(file, p['date'])}") if p else "no value"

    rows, points = [], []
    for w in windows:
        p, c = w["peaks"], w["screen"]["conditions"]
        rows.append({"Window": ui.esc(w["name"]), "From": ui.code(show_date(file, w["start"])),
                     "To": ui.code(w["end"] if w["end"] == "ongoing"
                                   else show_date(file, w["end"])),
                     "Peak ALT": at(p[organ.ALT]), "Peak AST": at(p[organ.AST]),
                     "Peak bilirubin": at(p[organ.BILI]), "Peak ALP": at(p[organ.ALP]),
                     **{ui.esc(k): ui.esc("met" if v is True else "not met" if v is False
                                          else "no value" if v is None else v)
                        for k, v in c.items()},
                     "Screen": ui.chip(organ.status(w)),
                     "Left out (no upper limit)": ui.code(w["no_limit"])})
        if w["edish"] and w["edish"]["at"] > 0 and w["edish"]["bilirubin"] > 0:
            points.append({"Window": w["name"], "From": show_date(file, w["start"]),
                           "ALT or AST x ULN": round(w["edish"]["at"], 2),
                           "Bilirubin x ULN": round(w["edish"]["bilirubin"], 2),
                           "Days apart": w["edish"]["days_apart"]})
    ui.table(rows)
    if points:
        st.altair_chart(_edish(points))
        st.caption("Each window's peak aminotransferase against its peak bilirubin, as multiples "
                   "of each value's own upper limit, on log axes; dashed lines at 3 and 2 x ULN. "
                   "Days apart: between the two peaks.")
    st.caption(f"{ui.evidence('observed')} values against the FDA's listing of possible Hy's "
               "law cases, for clinician review. A window opens at each treatment entry's start, "
               "drugs given alongside included; values after the start up to its end count. Met: "
               "the criteria state no confirmation. The last condition, no other explanation, is "
               f"a clinician's. {ui.source(scales.HYS_SOURCE)} · "
               f"{ui.source(organ.HYS_DAYS_SOURCE)}")


def render(file, store) -> None:
    to_review = organ.review(file)
    wb = ui.top(file, "organ", ABOUT, empty=NOT_ALERTED if to_review else ui.NO_ALERTS)
    if to_review:
        st.markdown(f"#### {REVIEW_HEAD}")
        for x in to_review:
            st.markdown(f"- {ui.evidence(x['evidence'])} {ui.esc(x['text'])}")
    if not labs.series(file):
        st.info("No lab results in this file. Import a lab CSV or type a value on Import.")
        ui.bottom(file, wb)
        return
    _kidney(file)
    _liver(file)
    _injury(file)
    ui.bottom(file, wb)
