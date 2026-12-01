"""Sequencing: each variant across samples with its allele fraction and interval, the grid of
every variant across every sample, the evidence ladder of one variant, what to watch under the
recorded treatments, allele fractions against the clonal range, burden, copy number and the
pathway map, and a search over them."""

from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from app import ui
from tumorkit import dna
from tumorkit.model import day_of, show_date
from tumorkit.workbench import genome, sequencing

MAX_ROWS = 200  # a gene-level table can hold thousands of genes: the rest are counted
MAX_LINES = 50  # search answers shown; the rest are counted


def _pct(x) -> str:
    return "not given" if x is None else f"{x:.1%}"


def _vafs(v: dict) -> str:
    return " → ".join("not given" if x is None else f"{x:.2f}" for x in v["vafs"])


def _interval(iv) -> str:
    return "" if iv is None else f"{iv[0]:.1%} to {iv[1]:.1%}"


def _type(t: str) -> str:
    return t or "not stated"


def _chart(file, rows: list[dict]):
    df = pd.DataFrame(rows)
    df["points"] = df.groupby("variant")["vaf"].transform("size")
    x = (alt.X("day:Q", title="day") if file.dates == "relative"
         else alt.X("date:T", title=None, axis=alt.Axis(format="%b %Y", labelAngle=0)))
    base = alt.Chart(df).encode(
        x=x, y=alt.Y("vaf:Q", title="allele fraction", scale=alt.Scale(domain=[0, 1])),
        color=alt.Color("variant:N", scale=alt.Scale(scheme="tableau10"),
                        legend=alt.Legend(orient="right", title=None)),
        tooltip=["variant", "sample", "type", "when", alt.Tooltip("vaf:Q", format=".2f")])
    lines = base.mark_line(point=alt.OverlayMarkDef(size=55))
    # a variant seen in one sample has no line: a ring keeps it visible over the others' points
    rings = base.transform_filter("datum.points == 1").mark_point(
        size=220, filled=False, strokeWidth=2.5, opacity=1)
    bars = base.mark_rule(strokeWidth=2, opacity=0.5).encode(y="lo:Q", y2="hi:Q")
    return ((bars + lines + rings).properties(height=200)
            .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3")
            .configure_view(stroke="#e6e9ee"))


def _segment_chart(segs: list[dict]):
    """Segments along the genome, chromosomes side by side in genome order."""
    offsets, at = {}, 0
    for s in segs:  # genome order already
        if s["chrom"] not in offsets:
            offsets[s["chrom"]] = at
            at += max(x["end"] for x in segs if x["chrom"] == s["chrom"])
    value = "log2" if any(s["log2"] is not None for s in segs) else "copies"
    df = pd.DataFrame([{"chrom": s["chrom"], "from": (s["start"] + offsets[s["chrom"]]) / 1e6,
                        "to": (s["end"] + offsets[s["chrom"]]) / 1e6, "value": s[value],
                        "where": f"{s['chrom']}:{s['start']:,}-{s['end']:,}"}
                       for s in segs if s[value] is not None])
    title = "log2 ratio (tumor / normal)" if value == "log2" else "copies"
    return (alt.Chart(df).mark_rule(strokeWidth=4).encode(
        x=alt.X("from:Q", title="genome (Mb, chromosomes in order)"), x2="to:Q",
        y=alt.Y("value:Q", title=title), color=alt.Color("chrom:N", legend=None),
        tooltip=["where", alt.Tooltip("value:Q", format=".2f")]).properties(height=180)
        .configure_axis(labelFontSize=11, labelColor="#4d5260", gridColor="#eef0f3")
        .configure_view(stroke="#e6e9ee"))


def _variants(file, samples, found) -> None:
    st.markdown("#### Variants")
    ui.table([{"Gene": ui.code(v["gene"]), "Change": ui.code(v["change"]),
               "Consequence": ui.esc(v["consequence"].replace("_", " ")),
               "Seen in": f"{len(v['samples'])} of {len(samples)}",
               "First seen": ui.code(show_date(file, v["first_seen"])),
               "Last seen": ui.code(show_date(file, v["last_seen"])),
               "Allele fraction": ui.esc(_vafs(v)),
               "95% interval (last)": ui.esc(_interval(v["intervals"][-1]))} for v in found],
             empty="No variants kept.")
    points = [{"variant": f"{v['gene']} {v['change']}", "sample": s, "type": _type(t),
               "date": e.date, "when": show_date(file, e.date), "day": day_of(file, e.date),
               "vaf": x, "lo": iv[0] if iv else x, "hi": iv[1] if iv else x}
              for v in found
              for s, x, i, t, iv in zip(v["samples"], v["vafs"], v["entry_ids"],
                                        v["sample_types"], v["intervals"], strict=True)
              for e in [file.entry(i)] if x is not None and e.date]
    if points:
        st.altair_chart(_chart(file, points), width="stretch")
        st.caption(f"{ui.evidence('observed')} allele fractions as each file reported them; "
                   f"bars: the 95% Wilson interval from the read counts "
                   f"({ui.evidence('model inference')}). Tissue and plasma fractions are not "
                   "directly comparable.")


def _grid(file) -> None:
    lon = sequencing.longitudinal(file)
    if not lon["rows"]:
        return
    st.markdown("#### Across samples")
    # a column header is plain text: the sample as it is written elsewhere, cut to 24 characters
    heads = [f"{s['sample'][:24]} · {show_date(file, s['date'])} · {_type(s['sample_type'])}"
             for s in lon["samples"]]
    heads = [h if heads.count(h) == 1 else f"{h} {s['entry_id']}"
             for h, s in zip(heads, lon["samples"], strict=True)]

    def text(c):
        if c["state"] == "detected":
            return "detected" + ("" if c["vaf"] is None else f" {c['vaf']:.1%}")
        return c["state"] if c["state"] != "blank" else ""

    ui.table([{"Variant": ui.code(f"{r['gene']} {r['change']}"),
               # st.table reads a header as Markdown: escaped, the name shows as written
               **{ui.esc(h): ui.esc(text(c)) for h, c in zip(heads, r["cells"], strict=True)}}
              for r in lon["rows"]])
    st.caption(f"{ui.evidence('observed')} Rule: {ui.esc(lon['rule'])}."
               + "".join(f"  \n{ui.esc(n[0].upper() + n[1:])}." for n in lon["notes"]))


def _ladder(file, found) -> None:
    st.markdown("#### Evidence for one variant")
    names = [f"{v['gene']} {v['change']}" for v in found]
    pick = st.selectbox("Variant", names, key="seq-ladder")
    if not pick:
        return
    gene, _, change = pick.partition(" ")
    ui.table([{"Rung": r["rung"], "What": ui.esc(r["label"]), "Evidence": ui.evidence(
        r["evidence"]), "Status": ui.esc(r["status"]),
        "Lines": "  \n".join(ui.esc(x) for x in r["lines"][:8]),
        "Would strengthen it": ui.esc(r["strengthen"])} for r in
        sequencing.ladder(file, gene, change)])
    st.caption("Evidence is what the file's evidence entries hold (look items up on Evidence). "
               "For clinician review, never a recommendation.")


def _watch(file) -> None:
    w = sequencing.watchlist(file)
    st.markdown("#### What to watch under the recorded treatments")
    ui.table([{"Under": ui.esc(r["under"]), "Alteration": ui.esc(r["alteration"]),
               "What the source reports": ui.esc(r["finding"]),
               "In whom": ui.esc(r["population"]),
               "Source": ui.esc(r["source"]) + (f" ({ui.esc(r['url'])})" if r["url"] else ""),
               "Level": ui.esc(r["level"]), "How the source looked": ui.esc(r["detect"])}
              for r in w["rows"]], empty=ui.esc(w["note"] or "Nothing to watch."))
    st.caption(f"{ui.evidence(w['evidence'])} {ui.esc(w['use'])}.")


def _fractions(file, samples) -> None:
    rows = [(e, a) for e in samples for a in genome.allele_fractions(file, e)]
    if not rows:
        return
    st.markdown("#### Allele fractions and the clonal range")
    ui.table([{"Sample": ui.code(genome.sample_name(e)), "Variant": ui.code(
        f"{a['gene']} {a['change']}"),
        "Reads": "" if a["depth"] is None else f"{a['alt']} of {a['depth']}",
        "Allele fraction": ui.esc(_pct(a["vaf"])),
        "95% interval": ui.esc(_interval((a["lo"], a["hi"]) if a["lo"] is not None else None)),
        "Purity": "" if a["purity"] is None else ui.esc(
            f"{a['purity']:.0%} ({a['purity_from']})"),
        "Copies": "" if a["copies"] is None else f"{a['copies']:g}",
        "Clonal range": ui.esc(_interval(a["clonal_range"])), "Fit": ui.esc(a["fit"]),
        "Cell fraction": ui.esc(f"{a['ccf']:.2f} ({a['ccf_low']:.2f} to {a['ccf_high']:.2f})"
                                if a["ccf"] is not None and a["ccf_low"] is not None
                                and a["ccf_high"] is not None
                                else f"not given: {a['ccf_why']}")} for e, a in rows])
    notes = sorted({a["note"] for _, a in rows if a["note"]})
    st.caption(f"{ui.evidence('observed')} reads; {ui.evidence('model inference')} interval, "
               f"fit and cell fraction (with its range at the interval's bounds). "
               f"{ui.esc(rows[0][1]['assumptions'])}. A cell fraction above 1 says the purity or "
               "the copy number is likely off. Copy number and purity come from the variant "
               "test, else from the one copy-number test of the same sample on the same date."
               + "".join(f"  \n{ui.esc(n[0].upper() + n[1:])}." for n in notes))


def _burden(samples) -> None:
    rows = [b for b in (genome.burden(e) for e in samples) if b["measured"]]
    if not rows:
        return
    st.markdown("#### Mutation burden")
    ui.table([{"Sample": ui.code(b["sample"]), "What was counted": ui.esc(b["counted"]),
               "Counted of records": f"{b['passed']} of {b['records']}",
               "Protein-altering counted": b["protein_altering"],
               "Rate per Mb": "" if b["rate"] is None else f"{b['rate']:.2f}",
               "95% interval": "" if b["low"] is None else f"{b['low']:.2f} to {b['high']:.2f}",
               "Territory": "" if b["territory_mb"] is None else f"{b['territory_mb']:g} Mb",
               "Territory from": ui.source(b["territory_source"]) if b["territory_source"]
               else ("the import" if b["territory_mb"] else "")} for b in rows])
    ref = rows[0]["reference"]
    counted = " · ".join(sorted({b["counted"] for b in rows}))  # a phrase may hold "; " itself
    st.caption(f"{ui.evidence('observed')} counts; {ui.evidence('model inference')} rate: "
               f"protein-altering calls ({ui.esc(counted)}), counted before any panel filter, "
               "per megabase of the stated territory; "
               f"{ui.source(rows[0]['interval_source'])}. "
               f"{ui.esc(rows[0]['uncertainty'])}. For reference, not applied: "
               f"{ref['rate']:g} per Mb, {ui.source(ref['source'])}.")


def _copy_number(file) -> None:
    entries = [e for e in dna.samples(file) if genome.landscape(e) or genome.segments(e)]
    if not entries:
        return
    st.markdown("#### Copy number")
    labels = [f"{genome.sample_name(e)} · {show_date(file, e.date)} · {e.id}" for e in entries]
    pick = st.selectbox("Copy-number sample", labels, index=len(labels) - 1, key="seq-cn")
    e = entries[labels.index(pick)] if pick in labels else entries[-1]
    d = e.details if isinstance(e.details, dict) else {}
    ui.strip([("Assay", d.get("assay") or "not stated"),
              ("Type", _type(dna.sample_type(e))),
              ("Purity", f"{d['purity']:.0%}" if isinstance(d.get("purity"), (int, float))
               else "not stated"),
              ("Ploidy", f"{d['ploidy']:g}" if isinstance(d.get("ploidy"), (int, float))
               else "not stated"),
              ("Estimates from", d.get("estimates_source") or "not stated")])
    pc = genome.ploidy_check(e)
    if pc:
        st.caption(f"{ui.evidence(pc['evidence'])} {ui.esc(pc['text'])} · "
                   f"{ui.source(pc['source'])}")
    rows = genome.landscape(e)
    if rows:
        altered = [r for r in rows if r["call"] in genome.ALTERED]
        shown = altered if len(rows) > MAX_ROWS else rows
        ui.table([{"Gene": ui.code(r["gene"]), "Chrom": ui.esc(r["chrom"]),
                   "Start": "" if r["start"] is None else f"{r['start']:,}",
                   "Copies": "" if r["copies"] is None else f"{r['copies']:g}",
                   "Call": ui.esc(r["call_text"]), "Evidence": ui.evidence(r["evidence"]),
                   "How": ui.esc(genome.how(r)),
                   "Threshold": ui.source(genome.threshold(r)) if r["call_from"] == "rule"
                   else ("the file's call" if r["call_from"] == "file" else "")}
                  for r in shown[:MAX_ROWS]])
        listed = len(shown[:MAX_ROWS])
        if listed < len(rows):
            st.caption(f"{len(rows):,} genes in this sample, {len(shown):,} with a gain, loss, "
                       f"amplification or deep deletion; the first {listed:,} of those are "
                       "listed.")
    segs = genome.segments(e)
    if segs:
        st.altair_chart(_segment_chart(segs), width="stretch")
        st.caption(f"{ui.evidence('observed')} {len(segs):,} segments as the file gives them. "
                   f"No gene call is made from segments: {ui.esc(genome.NO_GENE_COPIES)}.")


def _pathways(file) -> None:
    paths = genome.pathway_map(file)
    st.markdown("#### Pathways")
    if not paths:
        st.caption(ui.esc(f"The kit holds no pathway grouping with a source for "
                          f"{file.cancer or 'this cancer'}, so no pathway is drawn."))
        return

    def altered(p):
        if p["altered"]:
            return ", ".join(p["altered"])
        if len(p["unknown"]) == len(p["genes"]):
            return "no gene measured"
        if p["open"]:  # never "none" while a test of one of these genes may call a change
            return f"no single copy-number result for {', '.join(p['open'])}: see the next column"
        return "none among the genes measured"

    ui.table([{"Pathway": ui.esc(p["pathway"]), "Altered": ui.esc(altered(p)),
               # tied tests that differ, a gene no test calls, a neutral result beside a test
               # that calls a change: every test is shown, none is read as "not altered"
               "No single copy-number result": "  \n".join(
                   ui.esc(f"{n['gene']}: {n['copy_number']}") for n in p["genes"] if n["open"]),
               "Measured, not altered": ui.esc(", ".join(
                   f"{n['gene']} ({n['status']})" for n in p["genes"]
                   if not n["statuses"] and not n["open"] and n["status"] != "not measured")),
               "Not measured": ui.esc(", ".join(p["unknown"])),
               "Sources": "  \n".join(f"{ui.esc(s['cite'])}: {ui.esc(s['says'])}"
                                      for s in p["sources"])} for p in paths])
    st.caption(f"{ui.evidence('hypothesis')} {ui.esc(genome.PATHWAY_NOTE)}")


def _search(file) -> None:
    q = st.text_input("Search: a gene, amplified, deleted, burden, level A, resistance, a "
                      "pathway", key="seq-search")
    if not q.strip():
        return
    got = genome.search(file, q)
    if got["note"]:
        st.caption(ui.esc(got["note"]))
    lines = ([f"variant {v['gene']} {v['change']}" for v in got["variants"]]
             # a gene's copy number with every test that carries it: where a result comes from
             + [f"{r['gene']}: {r['text']}" for r in got["genes"]]
             + [f"pathway: {p}" for p in got["pathways"]]
             + [f"burden, {b['sample']}: {b['text']}" for b in got["burden"]]
             + [f"CIViC {i.get('ref', '')}: level {i.get('level', '')}, "
                f"{i.get('significance', '')}" for i in got["evidence"]])
    if len(lines) > MAX_LINES:  # a cut list says that it is cut
        lines = lines[:MAX_LINES] + [f"and {len(lines) - MAX_LINES:,} more answers, not shown"]
    if lines:
        st.markdown("  \n".join(ui.esc(x) for x in lines))


def render(file, store) -> None:
    wb = ui.top(file, "sequencing", "Variants across the sequenced samples, how well each is "
                                    "supported, what to watch, copy number, burden and "
                                    "pathways.")
    samples = sequencing._samples(file)
    cn = sequencing._cn_entries(file) or [e for e in dna.samples(file) if genome.segments(e)]
    if not samples and not cn:
        st.info("No sequencing in this file. Import a VCF, a MAF or a copy-number file on "
                "Import.")
        ui.bottom(file, wb)
        return
    _search(file)
    found = sequencing.variants(file)
    if samples:
        _variants(file, samples, found)
        _grid(file)
        if found:
            _ladder(file, found)
        _watch(file)
        _fractions(file, samples)
        _burden(samples)
    _copy_number(file)
    _pathways(file)
    st.markdown("#### Samples")
    ui.table([{"Sample": ui.code(genome.sample_name(e)),
               "Date": ui.code(show_date(file, e.date)),
               "Type": ui.esc(_type(dna.sample_type(e))),
               "Site": ui.esc(e.details.get("site") or ""),
               "Assay": ui.esc(e.details.get("assay") or ""),
               "Build": ui.esc(e.details.get("genome_build") or ""),
               "Panel": ui.esc(", ".join(e.details["panel"])
                               if isinstance(e.details.get("panel"), list) and e.details["panel"]
                               else "not stated (any gene)"),
               "Variants kept": len(genome.good_variants(e)),
               "Records not kept": e.details.get("rejected", 0),
               "From": ui.esc(e.source)} for e in dna.samples(file)])
    ui.bottom(file, wb)
