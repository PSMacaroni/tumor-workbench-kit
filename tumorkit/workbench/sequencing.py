"""Sequencing: variants across samples (first and last seen, allele fraction with its interval),
the evidence ladder of one variant, what to watch under the recorded treatments, a grid of every
variant across every sample, and the genome views (``tumorkit.workbench.genome``): copy number,
ploidy, burden and pathways. An alert when a variant is seen for the first time after the first
tissue sample, when a gene is amplified or deeply deleted, and when two ploidy estimates disagree.

Adapted from MuFFLe++ ``workbench/genomics.py`` (MIT): ``variants``, ``ladder``, ``watchlist``
and ``longitudinal_table``, for any cancer; evidence is read from the file's evidence entries,
never fetched here.
"""

from __future__ import annotations

from tumorkit import dna, drugs
from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    Source,
    count,
    finite,
    show_date,
    whole,
)
from tumorkit.workbench import Workbench, genome, register
from tumorkit.workbench.sequencing_data import WATCH

FIRST_SEEN_LATER = "first seen after the first sequenced sample"
FIRST_TYPES = ("tissue", "")  # plasma emergence is the ctDNA workbench's call
WILSON = Source(LITERATURE, "Wilson score interval, 95%: Wilson EB, J Am Stat Assoc "
                            "1927;22:209-212")
CLONAL = Source(LITERATURE, "the ABSOLUTE relation of allele fraction, purity and copy number: "
                            "Carter et al. Nat Biotechnol 2012;30:413-421, doi 10.1038/nbt.2203")
LONGITUDINAL_RULE = ("detected / not detected only where the sample looked (its panel covered "
                     "the gene, or its assay tracked the variant); blank = not covered or not "
                     "stated, never absent")


def _samples(file: PatientFile) -> list:
    """The active sequencing entries that test variants, in date order (not copy-number
    tests)."""
    return [e for e in dna.samples(file) if not dna.is_copy_number(e)]


def _vaf(v: dict):
    x = v.get("vaf")
    return x if finite(x) and 0 <= x <= 1 else None


def _interval(v: dict):
    alt, depth = v.get("alt"), v.get("depth")
    if whole(alt) and whole(depth) and depth > 0 and alt <= depth:
        return dna.wilson(alt, depth)
    return None


def variants(file: PatientFile, samples=None) -> list[dict]:
    """Variants grouped by (gene, change) across samples in date order. First and last seen come
    from dated samples only; a variant seen only in undated ones has None for both. Per sample:
    its type ("" not stated), read counts, allele fraction and Wilson interval (None without
    read counts)."""
    out: dict[tuple, dict] = {}
    for e in _samples(file) if samples is None else samples:
        for v in genome.good_variants(e):
            row = out.setdefault((v["gene"], v["change"]), {
                "gene": v["gene"], "change": v["change"],
                "consequence": v.get("consequence") if isinstance(v.get("consequence"), str)
                else "", "first_seen": None, "last_seen": None, "samples": [], "vafs": [],
                "entry_ids": [], "sample_types": [], "alts": [], "depths": [], "intervals": []})
            if e.date:
                row["first_seen"] = row["first_seen"] or e.date
                row["last_seen"] = e.date
            row["samples"].append(genome.sample_name(e))
            row["vafs"].append(_vaf(v))
            row["entry_ids"].append(e.id)
            row["sample_types"].append(dna.sample_type(e))
            row["alts"].append(v["alt"] if whole(v.get("alt")) else None)
            row["depths"].append(v["depth"] if whole(v.get("depth")) else None)
            row["intervals"].append(_interval(v))
    return list(out.values())


# --------------------------------------------------------------------------- evidence ladder

def _cancer(file) -> str:
    return file.cancer or "this cancer"


def _civic_line(i: dict) -> str:
    def t(key):
        x = i.get(key)
        return x[:40] if isinstance(x, str) and x else "?"
    drug = i["about"].get("drug") or "no therapy named"
    return (f"level {t('level')} · {t('significance')} · {t('direction')} · {t('profile')} · "
            f"{drug[:40]} · {t('citation')} ({t('ref')})")


def _drugs_of(i: dict) -> set:
    return {d.strip().lower() for d in str(i["about"].get("drug", "")).split(",") if d.strip()}


def _resists(i: dict) -> bool:
    return "resistance" in str(i.get("significance", "")).lower()


def ladder(file: PatientFile, gene: str, change: str) -> list[dict]:
    """Five rungs for one variant, each with its evidence type and what the record does not
    hold: detected (observed), interpreted (CIViC, hypothesis), predicted effect (Ensembl VEP,
    model inference), therapy evidence and resistance (CIViC, and the cancer's watch rows when a
    drug of their class is recorded; hypothesis, for clinician review). Evidence comes from the
    file's evidence entries; a rung whose source has no entry for the gene says "not looked
    up"."""
    row = next((v for v in variants(file) if (v["gene"], v["change"]) == (gene, change)), None)
    of_gene = genome.civic_items(file, gene)
    items = genome.civic_items(file, gene, change)
    specific = [i for i in items if i["about"].get("change") == change]
    therapy = [i for i in items if "sensitivity" in str(i.get("significance", "")).lower()]
    named = {d for i in items for d in _drugs_of(i)}
    resist = [i for i in of_gene if _resists(i)]
    resist += [i for i in genome.civic_entries(file) if i not in resist and named
               and _resists(i) and named & _drugs_of(i)]
    rx = treatments(file)
    lit = [r | {"under": under} for r, under in _watch_rows(file, rx) if r["gene"] == gene]
    vep = genome.vep_item(file, gene, change)
    where = _cancer(file)
    looked = bool(of_gene)
    levels = sorted({str(i.get("level") or "?") for i in items})
    if not levels or levels[0] not in "AB":
        strengthen2 = f"the saved items hold no level A or B item for this variant in {where}"
    elif not specific:
        strengthen2 = "the saved level A or B items are about the gene, not this change"
    else:
        strengthen2 = "the saved items hold a level A or B item for this change"
    if row:
        seen = [f"{s} ({show_date(file, file.entry(i).date)})"
                for s, i in zip(row["samples"], row["entry_ids"], strict=True)]
        reads = [("allele fraction not stated" if x is None else f"allele fraction {x:.1%}")
                 + ("" if iv is None else f" (95% interval {iv[0]:.1%} to {iv[1]:.1%}, "
                                          f"{a} of {d} reads)")
                 for x, iv, a, d in zip(row["vafs"], row["intervals"], row["alts"], row["depths"],
                                        strict=True)]
        detected = [f"{s}: {r}" for s, r in zip(seen, reads, strict=True)]
        no_reads = sum(iv is None for iv in row["intervals"])
        strengthen1 = (f"the record holds no read counts for {no_reads} of {len(seen)} samples"
                       if no_reads else "the record holds read counts for every sample")
        if len(seen) == 1:
            strengthen1 += "; it holds one sample with this variant"
    else:
        detected = ["not found in this file's sequencing"]
        strengthen1 = "the record holds no sample with this variant"
    starts = sorted(t["date"] for t in rx if t["date"])
    later = [e for e in _samples(file) if starts and e.date and e.date > starts[0]]
    strengthen5 = (f"the record holds {count(len(later), 'sample', 'samples')} taken after a "
                   "recorded treatment began" if later else
                   "the record holds no sample taken after a recorded treatment began")
    not_looked = f"not looked up: no CIViC item for {gene} is saved in this file"

    def status(found, source_looked=True):
        return "present" if found else "none among the saved items" if source_looked \
            else "not looked up"

    return [
        {"rung": 1, "label": "detected", "evidence": OBSERVED,
         "status": "observed" if row else "none", "lines": detected, "items": [],
         "strengthen": strengthen1},
        {"rung": 2, "label": "interpreted", "evidence": HYPOTHESIS,
         "status": status(items, looked),
         "lines": [_civic_line(i) for i in items] or (
             [f"the CIViC items saved for {gene} are about other changes"] if looked
             else [not_looked]),
         "items": items, "strengthen": strengthen2},
        {"rung": 3, "label": "predicted effect", "evidence": INFERENCE,
         "status": "present" if vep else "not looked up",
         "lines": genome.vep_lines(vep) if vep else
         ["not looked up: no Ensembl VEP prediction for this variant is saved in this file"],
         "items": [vep] if vep else [],
         "strengthen": "the record holds no functional assay of this change; a predictor "
                       "scores pathogenicity, not somatic oncogenicity"},
        {"rung": 4, "label": "therapy evidence (for clinician review)", "evidence": HYPOTHESIS,
         "status": status(therapy, looked),
         "lines": [_civic_line(i) for i in therapy] or (
             [f"no therapy item among the CIViC items saved for {gene} in {where}"] if looked
             else [not_looked]),
         "items": therapy,
         "strengthen": "what the saved items hold, for clinician review; never a "
                       "recommendation here"},
        {"rung": 5, "label": "resistance mechanisms", "evidence": HYPOTHESIS,
         "status": status(resist or lit, looked or bool(lit)),
         "lines": [_civic_line(i) for i in resist]
         + [f"{r['alteration']}, under {r['under']} · {r['source']} · in the trial: "
            f"{r['population']}" for r in lit]
         or ([f"no resistance item among the CIViC items saved for {gene}"] if looked
             else [not_looked]),
         "items": resist, "literature": lit, "strengthen": strengthen5},
    ]


# --------------------------------------------------------------------------- watch list

def treatments(file: PatientFile) -> list[dict]:
    """The active treatment entries with the drugs and classes their name and drugs name."""
    out = []
    for e in file.active:
        if e.kind != "treatment":
            continue
        listed = e.details.get("drugs") if isinstance(e.details, dict) else None
        text = " ".join([e.name] + [x for x in (listed or []) if isinstance(x, str)])
        out.append({"entry_id": e.id, "name": e.name, "date": e.date,
                    "agents": drugs.agents(text, file.cancer),
                    "classes": drugs.classes(text, file.cancer)})
    return out


def _watch_rows(file: PatientFile, rx: list[dict]) -> list[tuple]:
    """(row, what was given) for each of the cancer's watch rows whose drug class is recorded."""
    classes = {c for t in rx for c in t["classes"]}
    out = []
    for r in WATCH.get(file.cancer, ()):
        if r["under_class"] in classes:
            given = sorted({a for t in rx for a in t["agents"]
                            if r["under_class"] in drugs.classes(a, file.cancer)})
            out.append((r, f"{', '.join(given)} ({r['under_class']})"))
    return out


def watchlist(file: PatientFile) -> dict:
    """What a source reports emerging under the recorded treatments: the cancer's watch rows
    whose drug class was given, and CIViC resistance items saved in the file that name a
    recorded drug. A hypothesis for clinician review, never advice."""
    rx = treatments(file)
    agents = {a for t in rx for a in t["agents"]}
    rows = [{"under": under, "alteration": r["alteration"], "finding": r["finding"],
             "population": r["population"], "source": r["source"], "url": r["url"],
             "level": r["level"], "detect": r["detect"]} for r, under in _watch_rows(file, rx)]
    for i in genome.civic_entries(file):
        named = _drugs_of(i)
        if _resists(i) and named & agents:
            rows.append({"under": ", ".join(sorted(named & agents)),
                         "alteration": str(i.get("profile") or i["about"].get("gene"))[:40],
                         "finding": str(i.get("statement", ""))[:300], "population": "",
                         "source": f"CIViC {str(i.get('ref', ''))[:20]}: "
                                   f"{str(i.get('citation', ''))[:40]}",
                         "url": i.get("url", "") if isinstance(i.get("url"), str) else "",
                         "level": str(i.get("level", ""))[:5], "detect": ""})
    note = ("no treatment recorded in this file" if not rx else
            None if rows else "no sourced alteration for the recorded drugs in this kit's rows "
                              f"for {_cancer(file)} or the CIViC items saved in the file")
    return {"evidence": HYPOTHESIS, "use": "what a source reports, never advice",
            "treatments": rx, "rows": rows, "note": note}


# --------------------------------------------------------------------------- longitudinal

def _looked(e, gene: str, change: str) -> bool:
    d = e.details if isinstance(e.details, dict) else {}
    tracked = d.get("tracked")
    if isinstance(tracked, (list, tuple)) and tracked:
        return any(isinstance(t, dict) and (t.get("gene"), t.get("change")) == (gene, change)
                   for t in tracked)
    panel = d.get("panel")
    return isinstance(panel, (list, tuple)) and gene in panel


def longitudinal(file: PatientFile) -> dict:
    """One row per variant, one cell per sample (tissue, plasma, not stated) in date order:
    "detected" with its allele fraction and interval, "not detected" only where the sample
    looked, else "blank" (not covered, or its panel not stated: unknown, never absent)."""
    samples = _samples(file)
    rows = []
    for v in variants(file, samples):
        cells = []
        for e in samples:
            hit = next((x for x in genome.good_variants(e)
                        if (x["gene"], x["change"]) == (v["gene"], v["change"])), None)
            if hit is not None:
                iv = _interval(hit)
                cells.append({"state": "detected", "vaf": _vaf(hit),
                              "lo": iv[0] if iv else None, "hi": iv[1] if iv else None})
            else:
                cells.append({"state": "not detected" if _looked(e, v["gene"], v["change"])
                              else "blank", "vaf": None, "lo": None, "hi": None})
        rows.append({"gene": v["gene"], "change": v["change"], "cells": cells})
    tissue = [e for e in samples if dna.sample_type(e) == "tissue"]
    notes = []
    if len(tissue) <= 1:
        notes.append("one tissue sample or none (a sample of unstated type is not counted): a "
                     "blank cell is not re-sequenced, never absent")
    if any(dna.sample_type(e) == "plasma" for e in samples) and tissue:
        notes.append("plasma and tissue allele fractions are not directly comparable")
    if any(not dna.sample_type(e) for e in samples):
        notes.append("a sample whose type is not stated is not read as tissue or plasma")
    return {"samples": [{"entry_id": e.id, "sample": genome.sample_name(e), "date": e.date,
                         "sample_type": dna.sample_type(e),
                         "assay": e.details.get("assay", "") if isinstance(e.details, dict)
                         and isinstance(e.details.get("assay"), str) else ""} for e in samples],
            "rows": rows, "notes": notes, "rule": LONGITUDINAL_RULE, "evidence": OBSERVED}


# --------------------------------------------------------------------------- findings, alerts

def _interest(file: PatientFile) -> set:
    """Genes a copy-number finding or alert is raised for: the cancer's pathway genes, the genes
    with a sequenced variant, and the genes of evidence entries. A gene-level table holds
    thousands of genes; the rest are counted, not listed."""
    from tumorkit import genesets
    genes = {g for p in genesets.PATHWAYS.get(file.cancer, {}).values()
             for g in p.get("genes", ())}
    genes |= {v["gene"] for e in _samples(file) for v in genome.good_variants(e)}
    genes |= {i["about"]["gene"] for i in genome.civic_entries(file)}
    return genes


def _cn_entries(file: PatientFile) -> list:
    """The active entries holding copy number: copy-number tests, and variant tests that also
    carry gene-level copy number or segments."""
    return [e for e in dna.samples(file)
            if dna.is_copy_number(e) or genome.landscape(e) or genome.segments(e)]


OTHERS_SHOWN = 5  # genes named in each part of a finding about the other genes; the rest counted


def _label(tests) -> str:
    """Observed when each of these tests' calls is (the file's own call, or 0 copies); a call
    the rule made from copies and a ploidy makes the whole a model inference."""
    return OBSERVED if all(t["evidence"] == OBSERVED for t in tests) else INFERENCE


def _named(recs: list) -> str:
    """The first few genes with what every test of each calls, then how many more."""
    more = f" and {len(recs) - OTHERS_SHOWN:,} more" if len(recs) > OTHERS_SHOWN else ""
    return "; ".join(f"{r['gene'][:20]}: {genome.cn_text(r, short=True)}"
                     for r in recs[:OTHERS_SHOWN]) + more


def _cn_findings(file: PatientFile, interest: set) -> list[Finding]:
    """Every copy-number change an active test calls, said once (``genome.cn_results``). A gene
    of interest gets its own finding, which names every test that carries the gene. The other
    genes get one finding per group of tests that give their result (one test, or the tests
    tied on one date): each gene is counted once, by that result, and the first few are named
    with what each test calls. A gene-level table holds thousands of genes, so the rest are
    counted, not listed."""
    out, groups = [], {}
    for gene, r in genome.cn_results(file).items():
        if not r["changes"]:
            continue  # neutral or not called in every test: nothing to say
        if gene in interest:
            ids = tuple(dict.fromkeys(t["entry_id"] for t in r["tests"]))
            out.append(Finding(f"seq:cn:{gene}", f"{gene}: {genome.cn_text(r)}.",
                               _label(r["tests"]), "sequencing", ids,
                               {"value": r["copies"], "call": r["call"]}))
        else:
            groups.setdefault(tuple(r["entry_ids"]), []).append(r)
    for ids, recs in groups.items():
        stand, day = recs[0]["stand"], recs[0]["date"]
        tests = f"copy-number tests on {stand[0]['shown']}" if day else "undated copy-number tests"
        head = (f"Sample {stand[0]['sample'][:40]} ({ids[0]})" if len(ids) == 1 else
                f"{len(ids)} {tests} ({', '.join(ids)})")
        parts = (("amplified or deeply deleted", [r for r in recs if r["call"] in (2, -2)]),
                 ("gained or lost", [r for r in recs if r["call"] in (1, -1)]),
                 ("where the tests differ and none is picked", [r for r in recs if r["differ"]]),
                 ("neutral here and changed in another test", [r for r in recs if r["call"] == 0]))
        sources = {t["call_from"] for r in recs for t in r["stand"]}
        said = ("the file's calls" if sources == {"file"} else
                "the rule's calls (placeholder cutoffs)" if sources == {"rule"} else
                "the file's and the rule's calls")
        # the entries it rests on: the group's tests, then every other test its text names
        named = [t["entry_id"] for _, rs in parts for r in rs[:OTHERS_SHOWN] for t in r["tests"]]
        out.append(Finding(
            f"seq:cn:others:{ids[0]}" if len(ids) == 1 else
            f"seq:cn:others:{day or 'no date'}:{'+'.join(ids)}",
            f"{head}, genes outside the genes of interest: "
            + "; ".join(f"{len(rs):,} {what} ({_named(rs)})" for what, rs in parts if rs)
            + f"; by {said}.", _label([t for r in recs for t in r["tests"]]), "sequencing",
            tuple(dict.fromkeys([*ids, *named])), {"value": len(parts[0][1])}))
    return out


def first_seen_later(file: PatientFile) -> list[dict]:
    """The observations behind this workbench's "first seen in a later sample" alert, for any
    page that needs to know what sequencing already calls: each variant seen in a tissue or
    not-stated sample dated after the first such sample (a plasma sample is the ctDNA
    workbench's). ``{gene, change, entry_id, sample, date}`` name the first sample that holds
    the variant; ``first_entry_id`` is the first sample, and ``covered`` is False when that
    sample's panel did not list the gene. Nothing when the first sample has no date."""
    samples = [e for e in _samples(file) if dna.sample_type(e) in FIRST_TYPES]
    if not samples or not samples[0].date:
        return []
    first = samples[0]
    panel = first.details.get("panel") if isinstance(first.details, dict) else None
    return [{"gene": v["gene"], "change": v["change"], "entry_id": v["entry_ids"][0],
             "sample": v["samples"][0], "date": v["first_seen"], "first_entry_id": first.id,
             "covered": not (isinstance(panel, (list, tuple)) and v["gene"] not in panel)}
            for v in variants(file, samples)
            if v["first_seen"] and v["first_seen"] > first.date]


def findings(file: PatientFile) -> list[Finding]:
    total = len(_samples(file))
    out = []
    for v in variants(file):
        vafs = [f"{x:.2f}" for x in v["vafs"] if x is not None]
        fraction = f"; allele fraction {', then '.join(vafs)}" if vafs else ""
        # written with spaces ("Missense Mutation"); the stored details keep the file's spelling
        kind = f" ({v['consequence'].replace('_', ' ')})" if v["consequence"] else ""
        detail = {"value": v["vafs"][-1]} if v["vafs"][-1] is not None else {}
        if v["intervals"][-1] is not None:
            detail["uncertainty"] = {"low": round(v["intervals"][-1][0], 4),
                                     "high": round(v["intervals"][-1][1], 4),
                                     "method": "Wilson 95% interval from the read counts"}
        out.append(Finding(
            f"seq:{v['gene']}:{v['change']}",
            f"{v['gene']} {v['change']}{kind} seen in {len(v['samples'])} of {total} samples, "
            f"first {show_date(file, v['first_seen'])}, last {show_date(file, v['last_seen'])}"
            f"{fraction}.", OBSERVED, "sequencing", tuple(v["entry_ids"]), detail))
    out += _cn_findings(file, _interest(file))
    for e in _samples(file):
        b = genome.burden(e)
        if b["measured"]:
            rated = b["rate"] is not None
            detail = ({"value": b["rate"], "unit": "protein-altering calls per Mb",
                       "uncertainty": {"low": b["low"], "high": b["high"],
                                       "method": b["interval_method"],
                                       "note": b["uncertainty"]}} if rated
                      else {"value": b["protein_altering"], "unit": "calls"})
            out.append(Finding(f"seq:burden:{e.id}", f"Sample {b['sample'][:40]}: {b['text']}.",
                               INFERENCE if rated else OBSERVED, "sequencing", (e.id,), detail))
    for p in genome.pathway_map(file):
        if p["altered"]:
            out.append(Finding(f"seq:pathway:{p['pathway']}",
                               f"{p['pathway']}: {', '.join(p['altered'])} (a grouping from the "
                               "literature; not proof the pathway is active).", HYPOTHESIS,
                               "sequencing", (),
                               {"sources": [s["cite"] for s in p["sources"]]}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    """A variant first seen after the first tissue or not-stated sample (``first_seen_later``;
    plasma left to the ctDNA workbench); an amplification or deep deletion that stands for a
    gene of interest, also when tied tests share it or differ on it; two ploidy estimates that
    disagree."""
    out = []
    for s in first_seen_later(file):
        first = file.entry(s["first_entry_id"])
        why = ("Seen in a later sample only; the first sample may have held it below what the "
               "assay detects." if s["covered"] else
               f"The first sample's panel did not cover {s['gene']}, so it was not looked for "
               "there.")
        out.append(Alert(
            f"{s['gene']} {s['change']} first seen in sample {s['sample']} "
            f"({show_date(file, s['date'])}), not in the first sample "
            f"{genome.sample_name(first)} ({show_date(file, first.date)})",
            OBSERVED, FIRST_SEEN_LATER, None, s["date"], "moderate" if s["covered"] else "weak",
            why, 3, ("sequencing", s["entry_id"]), f"seq:{s['gene']}:{s['change']}:new"))
    interest = _interest(file)
    doubt = {}
    for e in _cn_entries(file):
        pc = genome.ploidy_check(e)
        doubt[e.id] = bool(pc and pc["disagree"])
        if doubt[e.id]:
            name = genome.sample_name(e)[:40]
            out.append(Alert(f"Sample {name}: {pc['text']}", INFERENCE,
                             "two ploidy estimates side by side", genome.PLOIDY_SOURCE, e.date,
                             "moderate", "Both are estimates; the copy-number calls by the rule "
                             "depend on which one holds.", 1, ("sequencing", e.id),
                             f"seq:ploidy:{e.id}"))
    for gene, r in genome.cn_results(file).items():
        if gene not in interest:
            continue
        # one call when a test, or tied tests that agree, give the result; when tied tests
        # differ, each amplification or deep deletion one of them calls is still raised
        for call in sorted({t["call"] for t in r["stand"]} & {2, -2}):
            rows = [t for t in r["stand"] if t["call"] == call]
            ruled = genome.by_rule(rows)
            unsure = any(doubt.get(t["entry_id"]) for t in rows)
            why = ("The rule's cutoffs are placeholders and the ploidy is an estimate." if ruled
                   else "0 copies: no copy of the gene left."
                   if all(t["call_from"] == "rule" for t in rows)
                   else "The file's own call; the caller's thresholds are not stated here.")
            if unsure:
                why += " The two ploidy estimates of this sample disagree."
            if r["differ"]:
                why += " The tests differ on this gene, and none is picked."
            text = genome.cn_text(r)
            out.append(Alert(
                f"{gene} {genome.CALLS[call]} in a tie: {text}" if r["differ"]
                else f"{gene}: {text}", _label(rows),
                "copy-number call: the file's, else copies against ploidy",
                next((genome.threshold(t) for t in rows if t["call_from"] == "rule"), None),
                rows[0]["date"], "weak" if ruled or unsure or r["differ"] else "moderate", why,
                2, ("sequencing", rows[0]["entry_id"]), f"seq:cn:{gene}:{call}"))
    return out


def summary(file: PatientFile) -> dict:
    n = len(_samples(file))
    cn = len([e for e in dna.samples(file) if dna.is_copy_number(e)])
    if not n and not cn:
        return {"headline": "No sequencing", "lines": [], "count": 0}
    found = findings(file)
    if not n:
        return {"headline": f"Copy number in {count(cn, 'sample', 'samples')}",
                "lines": [f.text for f in found], "count": cn}
    later = sum(a.key.endswith(":new") for a in alerts(file))
    variant_count = len(variants(file))
    return {"headline": f"{count(variant_count, 'variant', 'variants')} in "
                        f"{count(n, 'sample', 'samples')}, {later} first seen later",
            "lines": [f.text for f in found], "count": n + cn}


def methods() -> list[dict]:
    every = "every cancer"
    rows = [
        (f"a variant {FIRST_SEEN_LATER} (tissue and not-stated samples; plasma: the ctDNA "
         "workbench)", None, every),
        ("allele-fraction interval from read counts", WILSON, every),
        ("clonal range and cancer cell fraction from purity and copies", CLONAL, every),
        ("deep deletion: 0 copies", genome.DEEP_DELETION, every),
        ("loss and gain against the ploidy", genome.LOSS_GAIN, every),
        ("amplification: at least twice the ploidy", genome.AMPLIFICATION, every),
        ("five copy-number levels", genome.LEVELS, every),
        ("ploidy by the median rule, when no ploidy is stated", genome.MEDIAN_SOURCE, every),
        ("two ploidy estimates disagree", genome.PLOIDY_SOURCE, every),
        ("burden interval", genome.POISSON, every),
        ("burden rate over the exome", genome.EXOME_SOURCE, "exome assays"),
        ("reference rate beside the burden (shown, never applied)", genome.KEYNOTE_SOURCE,
         "shown for every cancer; measured in non-breast cohorts"),
    ]
    out = [{"rule": r, "source": s, "status": IMPLEMENTED, "applies_to": a} for r, s, a in rows]
    from tumorkit import genesets
    for cancer, sets in genesets.PATHWAYS.items():
        cites = sorted({genesets.reference(k).get("cite", "") for p in sets.values()
                        for k in p.get("sources", ())} - {""})
        out.append({"rule": "pathway grouping of genes (hypothesis)",
                    "source": Source(LITERATURE, "; ".join(cites)), "status": IMPLEMENTED,
                    "applies_to": cancer})
    for cancer, rows_ in WATCH.items():
        for r in rows_:
            out.append({"rule": f"watch: {r['alteration']} under {r['under_class']}",
                        "source": Source(LITERATURE, r["source"]), "status": IMPLEMENTED,
                        "applies_to": cancer})
    return out


WORKBENCH = register(Workbench(
    key="sequencing", title="Sequencing", kinds=("sequencing",), status=IMPLEMENTED,
    summary=summary, findings=findings, alerts=alerts, methods=methods,
    page="app.views.sequencing:render"))
