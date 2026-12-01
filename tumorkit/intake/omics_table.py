"""Omics tables: one ``omics`` entry per file, one value per gene (rna, methylation) or per
antibody (protein). Reads

* GDC STAR gene counts (``gene_id, gene_name, ..., tpm_unstranded``; the ``N_*`` summary rows
  skipped): RNA, TPM, keyed by ``gene_name``;
* GDC RPPA (``AGID, lab_id, catalog_number, set_id, peptide_target, protein_expression``):
  protein, log2, keyed by the array's own antibody name;
* a two-column table ``feature, value`` (comma, semicolon or tab): the layer and scale come from
  the options; a second column headed ``beta`` or ``beta_value`` is gene-level methylation.

A gene is its HGNC symbol: a row that gives only an Ensembl id is refused (the file does not say
the symbol). A probe-level methylation file (450K, EPIC) is refused: aggregate it to one value per
gene first. A second value for a feature keeps the first. Numbers use a decimal point, except in a
semicolon-separated file, where a decimal comma is read (``labs_csv.number``'s rule).
"""

from __future__ import annotations

import csv
import io
import os
import re

from tumorkit.intake import (
    Adapter,
    Option,
    Rejected,
    Result,
    check_size,
    decode,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake.labs_csv import header, number
from tumorkit.model import (
    NONNEGATIVE_SCALES,
    OMICS_LAYERS,
    OMICS_MAX_FEATURES,
    OMICS_SCALES,
    Entry,
    finite,
)

KEY = "omics_table"
LAYER_NAMES = {"rna": "RNA expression", "protein": "Protein", "methylation": "DNA methylation"}
FEATURE_HEADS = ("feature", "gene", "gene_name", "gene_symbol", "symbol", "hugo_symbol",
                 "antibody", "peptide_target")
BETA_HEADS = ("beta", "beta_value")
PROBE_HEADS = ("composite element ref", "composite_element_ref", "probe", "probe_id", "ilmnid",
               "id_ref")
_ENSEMBL = re.compile(r"ENS[A-Z]*G\d{11}(?:\.\d+)?(?:_PAR_Y)?", re.I)
# linear: the letters after the digits start with a non-digit, so the split point is unique
_PROBE = re.compile(r"(?:cg|ch\.\d+\.|rs)\d{5,}(?:[a-z_]\w*)?", re.I)
MAX_NAME = 64  # the model's longest feature name; checked before any pattern runs
FORMATS = ("GDC STAR gene counts, GDC RPPA, or a two-column table of feature and value")
EXAMPLE = (b"# gene-model: GENCODE v36 (synthetic example written by hand, not a real patient's; "
           b"gene ids are placeholders)\n"
           b"gene_id\tgene_name\tgene_type\tunstranded\tstranded_first\tstranded_second\t"
           b"tpm_unstranded\tfpkm_unstranded\tfpkm_uq_unstranded\n"
           b"N_unmapped\t\t\t1200\t1200\t1200\t\t\t\n"
           b"SYN-0001\tESR1\tprotein_coding\t5400\t2700\t2700\t48.2\t20.1\t25.3\n"
           b"SYN-0002\tPGR\tprotein_coding\t2100\t1050\t1050\t17.9\t7.5\t9.4\n"
           b"SYN-0003\tERBB2\tprotein_coding\t3900\t1950\t1950\t30.4\t12.7\t15.9\n"
           b"SYN-0004\tGZMA\tprotein_coding\t310\t155\t155\t6.1\t2.5\t3.2\n"
           b"SYN-0005\tPRF1\tprotein_coding\t240\t120\t120\t3.9\t1.6\t2.0\n")


def _cell(text: str, sep: str) -> float:
    """A cell as a finite number; ValueError with the reason otherwise."""
    t = number(text, ";" if sep == ";" else ",")  # a decimal comma only in a semicolon file
    try:
        x = float(t)
    except ValueError:
        raise ValueError(f"{text[:40]!r} is not a number") from None
    if not finite(x):
        raise ValueError(f"{text[:40]!r} is not a finite number")
    return x


def _layout(cols: list[str], layer: str, scale: str) -> dict | str:
    """Which columns hold the feature and the value, the layer, the scale and the assay; or the
    reason the file is refused."""
    def at(name):
        return cols.index(name) if name in cols else None

    if {"gene_id", "gene_name", "tpm_unstranded"} <= set(cols):
        return {"feature": at("gene_name"), "value": at("tpm_unstranded"), "id": at("gene_id"),
                "layer": "rna", "scale": "tpm", "assay": "GDC STAR gene counts (tpm_unstranded)",
                "fixed": True}
    if {"peptide_target", "protein_expression"} <= set(cols):
        return {"feature": at("peptide_target"), "value": at("protein_expression"), "id": None,
                "layer": "protein", "scale": "log2", "assay": "GDC RPPA", "fixed": True}
    if cols and cols[0] in PROBE_HEADS:
        return ("a probe-level methylation file: aggregate it to one value per gene first "
                "(this route keeps at most one value per gene)")
    if len(cols) != 2 or cols[0] not in FEATURE_HEADS:
        return f"not a table this route reads; it reads {FORMATS}"
    if cols[1] in BETA_HEADS and not layer and not scale:
        layer, scale = "methylation", "beta"
    if not (layer and scale):
        return ("a two-column table needs its layer and its scale: give the options layer "
                f"({', '.join(OMICS_LAYERS)}) and scale ({', '.join(OMICS_SCALES)})")
    return {"feature": 0, "value": 1, "id": None, "layer": layer, "scale": scale,
            "assay": "", "fixed": False}


def read(data, *, filename="", file=None, date=None, day=None, month=None, layer="", scale="",
         sample="", reference="", genes=None) -> Result:
    """One omics entry from the table; refused rows say their line (the header is line 1 after
    any ``#`` lines)."""
    try:
        check_size(data, what="omics table")
    except ValueError as err:
        return refused(filename, str(err))
    layer, scale = str(layer or "").strip().lower(), str(scale or "").strip().lower()
    if layer and layer not in OMICS_LAYERS:
        return refused(filename, f"layer {layer[:40]!r} is not one of {', '.join(OMICS_LAYERS)}")
    if scale and scale not in OMICS_SCALES:
        return refused(filename, f"scale {scale[:40]!r} is not one of {', '.join(OMICS_SCALES)}")
    try:
        when = resolve_when(file, date=date, day=day, month=month)
    except ValueError as err:
        return refused(filename, str(err))
    text, sep = header(decode(bytes(data)))
    try:
        rows = list(csv.reader(io.StringIO(text), delimiter=sep))
    except csv.Error as err:
        return refused(filename, f"not a readable table ({err})")
    if not rows:
        return refused(filename, f"no header; this route reads {FORMATS}")
    cols = [" ".join(c.strip().lower().split()) for c in rows[0]]
    lay = _layout(cols, layer, scale)
    if isinstance(lay, str):
        return refused(filename, lay)
    first = next((r for r in rows[1:] if any(c.strip() for c in r)), [""])
    cell = first[lay["feature"]].strip() if len(first) > lay["feature"] else ""
    if len(cell) <= MAX_NAME and _PROBE.fullmatch(cell):
        return refused(filename, "probe ids, not genes: aggregate to one value per gene first")
    if genes is not None and not isinstance(genes, (list, tuple, set, frozenset)):
        return refused(filename, "the genes option must be a list of gene symbols")
    keep = ({g.strip().upper() for g in genes if isinstance(g, str) and g.strip()} if genes
            else None)
    not_text = [g for g in genes or () if not isinstance(g, str)]
    odd = f"; {str(not_text[0])[:40]!r} is not a gene symbol" if not_text else ""
    out, values, skipped, seen_row = Result(), {}, 0, False
    folded, repeats, matched = {}, 0, 0  # lower-case name -> the name kept; STAR repeats
    for n, raw in enumerate(rows[1:], start=2):
        if not any(c.strip() for c in raw):
            continue
        seen_row = True
        feature = raw[lay["feature"]].strip() if len(raw) > lay["feature"] else ""
        if lay["id"] is not None:  # STAR: the gene id column
            gid = raw[lay["id"]].strip() if len(raw) > lay["id"] else ""
            if gid.startswith("N_") or gid.upper().endswith("_PAR_Y"):
                continue  # STAR's summary rows, and the Y copies of pseudoautosomal genes
            if not feature:
                out.rejected.append(Rejected(f"line {n}", f"{gid[:40]!r} has no gene symbol "
                                                           "in this file"))
                continue
            if feature in values:
                repeats += 1  # a gene name GENCODE gives to two ids: the first is kept
                continue
        if keep is not None and feature.upper() not in keep:
            skipped += 1
            continue
        matched += 1
        reason = _feature(feature, lay["layer"], values)
        if reason is None and feature.lower() in folded:
            reason = (f"{feature[:40]!r} differs only by case from "
                      f"{folded[feature.lower()][:40]!r}; the first is kept")
        if reason is None:
            cell = raw[lay["value"]].strip() if len(raw) > lay["value"] else ""
            reason = _value(cell, sep, lay["scale"])
        if isinstance(reason, str):
            out.rejected.append(Rejected(f"line {n}", reason))
            continue
        values[feature] = reason[0]
        folded[feature.lower()] = feature
    if not seen_row:
        return refused(filename, "the table has a header but no rows")
    if len(values) > OMICS_MAX_FEATURES:
        return refused(filename, f"{len(values):,} features; an omics entry holds at most "
                                 f"{OMICS_MAX_FEATURES:,} (aggregate to one value per gene first)")
    if keep is not None and not matched:
        given = ("the 1 gene given is not" if len(genes) == 1 else
                 f"none of the {len(genes)} genes given is")
        return refused(filename, f"{given} in the table{odd}")
    if not values:
        return out
    if odd:
        out.notes.append(f"the genes option: {odd[2:]}")
    if lay["fixed"] and ((layer and layer != lay["layer"]) or (scale and scale != lay["scale"])):
        out.notes.append(f"the file's format sets layer {lay['layer']} and scale {lay['scale']}; "
                         "the layer and scale options were not used")
    if skipped:
        out.notes.append(f"{len(values):,} features kept of {len(values) + skipped:,} "
                         "(the genes option)")
    if repeats:
        out.notes.append(f"{repeats:,} rows repeat a gene name already read; the first value of "
                         "each was kept")
    ref = str(reference or "").strip()
    if not ref:
        out.notes.append("no reference cohort stated: the workbench gives no percentile or "
                         "cutoff for these values")
    elif lay["scale"] != "z-score":
        out.notes.append(f"the reference cohort {ref[:40]!r} is recorded, but the values are on "
                         f"the {lay['scale']} scale, not z-scores, so it is used for no cutoff")
    else:
        out.notes.append(f"values are z-scores relative to the cohort {ref[:40]!r}")
    details = {"layer": lay["layer"], "scale": lay["scale"], "values": values,
               "sample": str(sample or "").strip(), "assay": lay["assay"],
               "reference": {"name": ref, "n": None} if ref else None,
               "rejected": len(out.rejected)}
    out.entries.append(Entry(
        kind="omics", name=f"{LAYER_NAMES[lay['layer']]} ({lay['scale']})",
        result=f"{len(values):,} features", date=when, workbench="omics", details=details,
        source=f"{KEY}: {os.path.basename(filename)}" if filename else KEY))
    return out


def _feature(feature: str, layer: str, values: dict) -> str | None:
    """Why a feature name is refused, or None."""
    if not feature:
        return "no feature name"
    if len(feature) > MAX_NAME:
        return f"{feature[:40]!r} is longer than {MAX_NAME} characters"
    if layer != "protein" and _ENSEMBL.fullmatch(feature):
        return f"{feature[:40]!r} is an Ensembl id; this file gives no gene symbol for it"
    if layer == "methylation" and _PROBE.fullmatch(feature):
        return (f"{feature[:40]!r} is a probe, not a gene: aggregate to one value per gene "
                "first")
    if feature in values:
        return f"a second value for {feature[:40]!r}; the first is kept"
    return None


def _value(cell: str, sep: str, scale: str):
    """``(number,)`` for a usable value, else why it is refused."""
    if cell.upper() in ("", "NA", "NAN", "NULL", "N/A"):
        return "no value"
    try:
        x = _cell(cell, sep)
    except ValueError as err:
        return str(err)
    if scale == "beta" and not 0 <= x <= 1:
        return f"beta {x:g} is outside 0 to 1"
    if scale in NONNEGATIVE_SCALES and x < 0:
        return f"{scale} {x:g} is below 0"
    return (x,)


def _accepts(filename: str, head: bytes) -> bool:
    low = bytes(head[:4096]).lower()
    if b"gene-model" in low or (b"gene_id" in low and b"tpm_unstranded" in low):
        return True
    if b"peptide_target" in low and b"protein_expression" in low:
        return True
    first = header(decode(bytes(head[:4096])))[0].split("\n", 1)[0].strip().lower()
    cells = [c.strip() for c in re.split(r"[,;\t]", first)]
    return (filename.lower().endswith((".csv", ".tsv", ".txt")) and len(cells) == 2
            and cells[0] in FEATURE_HEADS)


ADAPTER = register(Adapter(
    KEY, "Omics table (RNA, protein, methylation)", _accepts, read, example=EXAMPLE,
    example_name="omics.tsv",
    about="GDC STAR gene counts (TPM), GDC RPPA (log2), or a two-column table of gene or "
          "antibody and value with its layer and scale: one omics entry, one value per gene",
    options=(
        Option("date", "Date", "date"),
        Option("layer", "Layer (a two-column table)", "choice", OMICS_LAYERS),
        Option("scale", "Scale (a two-column table)", "choice", OMICS_SCALES,
               help="z-score: give the reference cohort too"),
        Option("reference", "Reference cohort",
               help="the cohort z-scores or centred values are relative to; empty: none"),
        Option("sample", "Sample name"),
        Option("genes", "Keep only these genes", "genes", help="a comma list; empty: all"))))
