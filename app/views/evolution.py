"""Evolution: resistance routes the literature describes for the treatments this patient has had
(hypotheses), the clonal order of a sample's mutations and each variant's share of cells across
samples (model inferences), and the rules the view applies."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit import dna
from tumorkit.model import show_date
from tumorkit.workbench import REGISTRY
from tumorkit.workbench import evolution as evo

ABOUT = ("The record read as a history of the tumor. What a cited source observed under a drug "
         "class this patient has had is a hypothesis, for clinician review: it never says what "
         "to give. Clonal order and cell fractions are model inferences, computed only when the "
         "sample states its purity and the file gives the gene's copies.")
REVIEW_HEAD = "For clinician review (observed changes a cited source links to a drug class)"
NOT_ALERTED = ("No alert is raised here: an observation is alerted once in the app, and the "
               "lines below are alerted on another page or rest on no recorded drug of the "
               "row's class before them.")


def _date(file, day) -> str:
    return ui.code(show_date(file, day)) if day else ui.code("no date")


def _num(x, digits: int = 2) -> str:
    return "" if x is None else f"{x:.{digits}f}"


def _item(file, it: dict) -> None:
    with st.expander(f"{it['event']} · {it['status'][:80]}"):
        st.markdown(f"{ui.evidence(it['evidence'])} {ui.chip(it['strength'])} "
                    f"{ui.chip('for clinician review', 'orange')}")
        st.markdown(f"**Status:** {ui.esc(it['status'])}")
        st.markdown("**What in this record it rests on:**\n"
                    + "\n".join(f"- {ui.esc(w)}" for w in it["why"]))
        st.markdown(f"**What would count as seeing it in the record:** {ui.esc(it['seen_as'])}")
        st.markdown(f"**How the sources found it:** {ui.esc(it['found_by'])}")
        st.markdown(f"**The setting they studied:** {ui.esc(it['setting'])}")
        st.markdown(f"**A cohort's frequency, not this patient's probability:** "
                    f"{ui.esc(it['frequency'])}")
        ui.table([{"Says": ui.esc(e["says"]), "Cohort": ui.esc(e["cohort"]),
                   "Frequency": ui.esc(e["frequency"]),
                   "Source": ui.esc(f"{e['source']['cite']}, {e['source']['journal']}, PMID "
                                    f"{e['source']['pmid']}, doi {e['source']['doi']}")}
                  for e in it["support"]])
        if it["against"]:
            st.markdown("**Against, or limits:**")
            ui.table([{"Says": ui.esc(a["says"]),
                       "Here": "applies to this file" if a["applies_here"] else "",
                       "Source": ui.esc(f"{a['source']['cite']}, PMID {a['source']['pmid']}")}
                      for a in it["against"]])
        if it["watch"]:
            st.caption(ui.esc("The same change under the same drug class is a row of the "
                              "Sequencing page's watch list (" + "; ".join(it["watch"]) + "); it "
                              "is alerted there and on the ctDNA page, not here."))
        if it["civic"]:
            ui.table([{"CIViC item": ui.code(c["ref"]), "Level": ui.esc(c["level"]),
                       "Profile": ui.esc(c["profile"]), "Significance": ui.esc(c["significance"]),
                       "Entry": ui.code(c["entry_id"])} for c in it["civic"]])


def _clonal(file) -> None:
    samples = [e for e in dna.samples(file) if not dna.is_copy_number(e)]
    if not samples:
        st.caption("No sequencing in this file: nothing to order.")
        return
    for e in samples:
        c = evo.clonal_of(file, e)
        head = f"Sample {c['sample'][:40]} ({show_date(file, c['date'])}): {c['status']}"
        st.markdown(f"{ui.evidence(c['evidence'])} {ui.esc(head)}")
        if c["status"] != "computed":
            continue
        st.caption(ui.esc(f"Purity {c['purity']:.2f} ({c['purity_from']}); copies from "
                          f"{c['copies_from'] or 'not stated'}. Assumptions: {c['assumptions']}."))
        ui.table([{"Variant": ui.code(v["variant"]), "Reads": f"{v['alt']} of {v['depth']}",
                   "Allele fraction (95%)": f"{v['vaf']:.3f} ({v['lo']:.3f} to {v['hi']:.3f})",
                   "Copies": f"{v['copies']:g}",
                   "Cell fraction (95%)": f"{v['ccf']:.2f} ({v['ccf_low']:.2f} to "
                                          f"{v['ccf_high']:.2f})"}
                  for v in c["variants"][:evo.PAIR_LIMIT]])
        for o in c["orderings"][:10]:
            st.markdown(f"- {ui.esc(o)}")
        for n in c["notes"] + [f"{m['variant']}: {m['why']}" for m in c["missing"][:10]]:
            st.caption(ui.esc(n))


def _dynamics(file) -> None:
    rows = [r for r in evo.dynamics(file) if len(r["points"]) > 1]
    if not rows:
        st.caption("No variant is reported by more than one sample of this file.")
        return
    ui.table([{"Variant": ui.code(f"{r['gene']} {r['change']}"),
               "Samples": "  \n".join(
                   f"{ui.esc(p['sample_type'] or 'type not stated')} {_date(file, p['date'])}: "
                   + ui.esc(p["call"]
                            + (f", allele fraction {p['vaf']:.3f}" if p["vaf"] is not None else "")
                            + (f", cell fraction {p['ccf']:.2f} ({p['ccf_low']:.2f} to "
                               f"{p['ccf_high']:.2f})" if p["ccf"] is not None else
                               f", no cell fraction: {p['ccf_why']}"))
                   for p in r["points"][:8])} for r in rows[:200]])
    st.caption("A plasma call is the ctDNA page's. A tissue sample that did not report a variant "
               "is not shown: not looked for, or below what its assay detects, never the variant "
               "going away.")


def render(file, store) -> None:
    wb = REGISTRY["evolution"]  # registered by importing evolution, before WORKBENCHES lists it
    hs = evo.hypotheses(file)
    to_review = [it for it in hs["items"] if it["seen"]]
    alerts = wb.alerts(file)
    ui.header(file, wb.title)
    st.markdown(f"{ui.esc(ABOUT)} {ui.chip(wb.status)}")
    st.markdown("#### Look here first")
    ui.alerts(file, alerts, empty=NOT_ALERTED if to_review else ui.NO_ALERTS)
    if to_review:
        st.markdown(f"#### {REVIEW_HEAD}")
        for it in to_review:
            st.markdown(f"- {ui.evidence(it['evidence'])} "
                        + ui.esc(f"{it['event']}: {it['status']}"))

    st.markdown("#### Hypotheses from the literature")
    for n in hs["notes"]:
        st.caption(ui.esc(n))
    if hs["context"] is None:
        st.info(ui.esc(hs["notes"][0]))
    else:
        st.caption(ui.esc(hs["rule"]))
        for it in hs["items"]:
            _item(file, it)
        if hs["not_raised"]:
            st.markdown("#### Rows not raised for this file")
            ui.table([{"Row": ui.esc(s["event"]), "Why not": ui.esc(s["reason"])}
                      for s in hs["not_raised"]])

    st.markdown("#### Clonal order")
    _clonal(file)
    st.markdown("#### Across samples")
    _dynamics(file)
    st.markdown("#### Rules this view applies")
    ui.table([{"Rule": ui.esc(c["rule"]), "Why": ui.esc(c["text"]),
               "Sources": ui.esc("; ".join(f"{s['cite']}, PMID {s['pmid']}"
                                           for s in c["sources"]) or "a rule of this view")}
              for c in evo.constraints()])
    st.markdown("#### Details")
    ui.findings(file, wb.findings(file))
    st.markdown("#### Sources")
    ui.sources(wb)
