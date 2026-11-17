"""Omics: the patient's RNA, protein and methylation layers, each recorded biomarker beside its
gene's own measurement, promoter methylation, cytolytic activity, the gene sets and subtype
centroids a project supplies, and a search over all of it."""

from __future__ import annotations

import streamlit as st

from app import ui
from tumorkit.model import show_date
from tumorkit.workbench import omics

ABOUT = ("The measured RNA, protein and methylation layers of this file. A value is shown as "
         "measured. A call against a reference (high or low, a subtype, an immune level) is a "
         "model inference, and with no reference cohort stated none is made.")


def _layers(file, found: dict) -> None:
    rows = []
    for layer, e in found.items():
        d = e.details if isinstance(e.details, dict) else {}
        rows.append({"Layer": ui.esc(omics.LAYER_NAMES[layer]),
                     "Scale": ui.code(omics.scale_of(e) or "not stated"),
                     "Features": f"{len(omics.values_of(e)):,}",
                     "Assay": ui.esc(d.get("assay") or ""), "Sample": ui.esc(d.get("sample") or ""),
                     "Date": ui.code(show_date(file, e.date)),
                     "Reference cohort": ui.esc(omics.reference_text(e)),
                     "Entry": ui.code(e.id)})
    ui.table(rows)


REVIEW_HEAD = "For clinician review (placeholder cutoffs, so no alert is raised)"
NOT_ALERTED = ("No alert is raised here: the cutoffs behind these lines are placeholders. The "
               "lines for clinician review are listed below.")


def _status(status: str) -> str:
    """A status chip; a disagreement is coloured like the other placeholder calls."""
    return ui.chip(status, "orange" if status == omics.DISAGREE else "gray")


def render(file, store) -> None:
    to_review = omics.review(file)
    wb = ui.top(file, "omics", ABOUT, empty=NOT_ALERTED if to_review else ui.NO_ALERTS)
    if to_review:
        st.markdown(f"#### {REVIEW_HEAD}")
        for x in to_review:
            st.markdown(f"- {ui.evidence(x['evidence'])} {ui.esc(x['text'])}")
    found = omics.layers(file)
    if not found:
        st.info("No omics in this file. Import an omics table (GDC STAR gene counts, GDC RPPA, "
                "or a two-column table of gene and value) on Import.")
        ui.bottom(file, wb)
        return
    st.markdown("#### Layers")
    _layers(file, found)

    st.markdown("#### Recorded markers beside their genes")
    ui.table([{"Marker": ui.esc(x["marker"]), "Layer": ui.esc(x["layer"]),
               "Line": ui.esc(x["text"]), "Status": _status(x["status"]),
               "Evidence": ui.evidence(x["evidence"]), "Check": ui.esc(x["check"])}
              for x in omics.marker_lines(file)],
             empty=ui.esc(f"No marker data for {file.cancer} cancer, or no RNA or protein "
                          "layer."))

    st.markdown("#### Promoter methylation")
    ui.table([{"Gene": ui.code(x["gene"]), "Line": ui.esc(x["text"]),
               "Call": "" if x["methylated"] is None else ui.chip(
                   ("methylated" if x["methylated"] else "unmethylated")
                   + " · placeholder cutoff", "orange"),
               "Status": ui.chip(x["status"]), "Evidence": ui.evidence(x["evidence"]),
               "Why this gene": ui.esc(f"{x['why']} ({x['source']})")}
              for x in omics.methylation_lines(file)],
             empty="No methylation layer, or no genes named for this cancer.")

    st.markdown("#### Cytolytic activity")
    imm = omics.immune(file)
    st.markdown(f"{ui.evidence(imm['evidence'])} "
                + ui.esc(imm.get("text") or f"Not scored: {imm['why']}."))
    st.caption(ui.esc(f"Uncertainty: {imm['uncertainty']}. Source: {imm['source']}"))

    st.markdown("#### Gene sets")
    rna = found.get("rna")
    sets = omics.sets_for(file)
    if not sets:
        st.caption("No gene sets supplied for this file: none ship with the kit (docs/omics.md "
                   "says why); a project passes its own.")
    elif rna is None:
        st.caption("Gene sets are scored on the RNA layer, and this file has none.")
    else:
        ui.table([{"Set": ui.esc(name), "Line": ui.esc(omics.set_text(name, s)),
                   "Evidence": ui.evidence(s["evidence"])}
                  for name, s in omics.set_scores(rna, sets).items()])

    st.markdown("#### Subtype")
    rows = omics.subtypes(file)
    if not rows:
        st.caption(ui.esc(f"No subtype centroids supplied for {file.cancer} cancer: none ship "
                          "with the kit (PAM50's table may not be copied); a project supplies "
                          "its own."))
    ui.table([{"Scheme": ui.esc(s["scheme"]), "Line": ui.esc(omics.subtype_text(s)),
               "Evidence": ui.evidence(omics.INFERENCE) if s.get("call") else ui.chip("no call"),
               "Source": ui.esc(s["source"])} for s in rows], empty="")

    st.markdown("#### Search")
    query = st.text_input("A gene, an antibody or a word (every word must match)",
                          key="omics-search", max_chars=200)
    if query.strip():
        res = omics.search(file, query)
        if res["note"]:
            st.caption(ui.esc(res["note"]))
        ui.table([{"Kind": ui.esc(h["kind"]), "Name": ui.code(h["name"]),
                   "Line": ui.esc(h["text"])} for h in res["hits"]], empty="")
    ui.bottom(file, wb)
