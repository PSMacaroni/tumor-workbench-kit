"""Copy number: a segment file or a gene-level table, plain or gzip, as one sequencing entry with
no variants (a copy-number test, not a variant test that found nothing).

Segment files: IGV/DNAcopy ``.seg`` (``ID, chrom, loc.start, loc.end, num.mark, seg.mean``), GDC
Copy Number Segment (``GDC_Aliquot, Chromosome, Start, End, Num_Probes, Segment_Mean``), both
read as log2 ratios of tumor to normal; GDC ASCAT segments (``Chromosome, Start, End,
Copy_Number, ...``), read as total copies. Gene level: GDC gene-level copy number (``gene_id,
gene_name, chromosome, start, end, copy_number, ...``), total copies; cBioPortal discrete copy
number, wide (``Hugo_Symbol`` [, ``Entrez_Gene_Id``] and one sample column) or long
(``Hugo_Symbol, Sample_Id, Value``), calls from -2 to 2 as in GISTIC. Headers and cells quoted
by R's ``write.table`` are read without their quotes.

Positions are read as the file gives them (1-based, start and end inside the segment); a
``chr`` prefix is dropped. One sample per import. The ``genes`` option keeps only the genes it
lists (before the row cap is counted) and records them as the entry's ``panel``. A row that
cannot be read is refused with its line; the rows with no value at all are refused together.
"""

from __future__ import annotations

import os
import re

from tumorkit.intake import (
    Adapter,
    Option,
    Rejected,
    Result,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake.labs_csv import header, number
from tumorkit.intake.variants import decimal, unzip
from tumorkit.model import LIST_CAPS, SAMPLE_TYPES, Entry, finite

KEY = "copy_number"
MAX_SEGMENTS = LIST_CAPS["segments"]
MAX_GENES = LIST_CAPS["copy_number"]
BLANK = ("", "na", "nan", ".", "null", "none")
_POSITION = re.compile(r"[0-9]{1,10}")
IDS = ("id", "sample", "gdc_aliquot", "sample_id", "id.sample", "tumor_sample_barcode")
FROM_FILE = ("the sample name {!r} came from the file: check that it is not a patient "
             "identifier")
EXAMPLE = (b"#Synthetic example, written by hand; not a real patient's segments.\n"
           b"ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\n"
           b"SYNTHETIC-EXAMPLE-T1\t8\t127700000\t128000000\t40\t0.9\n"
           b"SYNTHETIC-EXAMPLE-T1\t17\t39600000\t39800000\t35\t1.6\n")


def chrom(text) -> str:
    """A chromosome as the kit writes it: no ``chr`` prefix, X and Y upper case, ``MT`` for the
    mitochondrion; "" for anything that is not text."""
    if not isinstance(text, str):
        return ""
    c = text.strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return "MT" if c.upper() in ("M", "MT") else c.upper() if c.lower() in ("x", "y") else c


def _unquote(cell: str) -> str:
    c = cell.strip()
    return c[1:-1].strip() if len(c) >= 2 and c[0] == c[-1] and c[0] in "\"'" else c


def _col(names: list[str], *wanted: str) -> int | None:
    return next((names.index(w) for w in wanted if w in names), None)


def _layout(names: list[str]) -> dict:
    """Which format the header is, and the columns to read."""
    gene = _col(names, "gene_name", "hugo_symbol")
    if gene is not None and "copy_number" in names:
        return {"kind": "gene", "assay": "GDC gene-level copy number", "gene": gene,
                "copies": names.index("copy_number"), "chrom": _col(names, "chromosome", "chrom"),
                "start": _col(names, "start")}
    if gene is not None and "value" in names and "sample_id" in names:
        return {"kind": "call", "assay": "cBioPortal discrete copy number", "gene": gene,
                "call": names.index("value"), "id": names.index("sample_id")}
    if names[:1] == ["hugo_symbol"]:
        samples = [i for i, n in enumerate(names) if n not in ("hugo_symbol", "entrez_gene_id",
                                                               "cytoband")]
        if len(samples) != 1:
            raise ValueError(f"the table holds {len(samples)} sample columns: import one sample "
                             "at a time")
        return {"kind": "call", "assay": "cBioPortal discrete copy number", "gene": 0,
                "call": samples[0], "named": samples[0]}
    where = {"chrom": _col(names, "chrom", "chromosome", "chr"),
             "start": _col(names, "loc.start", "start"), "end": _col(names, "loc.end", "end"),
             "id": _col(names, *IDS)}
    if None not in (where["chrom"], where["start"], where["end"]):
        log2 = _col(names, "seg.mean", "segment_mean", "log2", "log2ratio")
        if log2 is not None:
            return {"kind": "segment", "assay": "segments (log2 ratio)", "log2": log2, **where}
        if "copy_number" in names:
            return {"kind": "segment", "assay": "GDC ASCAT segments (copies)",
                    "copies": names.index("copy_number"), **where}
    raise ValueError("not a copy-number file: expected a segment file (chrom, start, end and "
                     "seg.mean, Segment_Mean or Copy_Number) or a gene table (gene_name and "
                     "copy_number, or Hugo_Symbol with calls)")


def _value(cell: str, sep: str):
    """A cell's number, or None ("6,500", "1e999", text). A dot is always a decimal point here
    ("1.234" and "8.000" are high copy numbers, never thousands); only a cell holding a comma
    goes through ``labs_csv.number``'s decimal-comma rule."""
    t = cell.strip()
    if "," not in t:
        return decimal(t)
    try:
        return decimal(number(t, sep))
    except ValueError:
        return None


def _options(sample_type, purity, ploidy, estimates_source, genes) -> dict:
    out = {}
    if sample_type not in (None, ""):
        if sample_type not in SAMPLE_TYPES:
            raise ValueError(f"sample type {str(sample_type)[:40]!r} is not one of "
                             f"{', '.join(SAMPLE_TYPES)}")
        out["sample_type"] = sample_type
    for key, value, top in (("purity", purity, 1.0), ("ploidy", ploidy, 10.0)):
        if value in (None, ""):
            continue
        try:
            x = float(value)
        except (TypeError, ValueError, OverflowError):
            x = float("nan")
        if not (finite(x) and 0 < x <= top):
            hint = (" (give a fraction: 0.6 for 60%)" if key == "purity" and finite(x) and x > 1
                    else "")
            raise ValueError(f"{key} {str(value)[:40]!r} is not a number above 0 and at most "
                             f"{top:g}{hint}")
        out[key] = x
    if "purity" in out and out.get("sample_type") == "plasma":
        raise ValueError("a plasma sample states its tumor fraction, not a purity")
    if estimates_source not in (None, ""):
        if not isinstance(estimates_source, str):
            raise ValueError("the estimates' source must be text")
        out["estimates_source"] = estimates_source.strip()[:120]
    if genes is not None and not (isinstance(genes, (list, tuple, set))
                                  and all(isinstance(g, str) for g in genes)):
        raise ValueError("the genes must be a list of gene symbols")
    return out


def read(data, *, filename="", file=None, date=None, day=None, month=None, sample="",
         sample_type="", purity=None, ploidy=None, estimates_source="", genes=None) -> Result:
    """One copy-number entry; each row not kept refused with its line. ``genes``: keep only
    these (a gene-level table), recorded as the entry's panel."""
    try:
        when = resolve_when(file, date=date, day=day, month=month)
        extra = _options(sample_type, purity, ploidy, estimates_source, genes)
        keep = {g.strip().upper() for g in genes if g.strip()} if genes else None  # any case
        full = unzip(data)
        text, sep = header(full)
        lines = text.splitlines()
        first = full[:len(full) - len(text)].count("\n") + 1  # the header's line
        raw = [_unquote(c) for c in lines[0].split(sep)] if lines else []
        names = [c.lower() for c in raw]
        if not names or names == [""]:
            raise ValueError("the file has no header line")
        lay = _layout(names)
        if "named" in lay:  # a wide table's one sample column, as the file spells it
            lay["named"] = raw[lay["named"]][:64]
        rows, out, named = _rows(lines[1:], sep, lay, first + 1,
                                 keep if lay["kind"] != "segment" else None)
    except ValueError as err:
        return refused(filename, str(err))
    if keep and lay["kind"] == "segment":
        out.notes.append("the genes option applies to gene-level tables: every segment is kept")
    if not rows and keep and lay["kind"] != "segment":
        return refused(filename, f"none of the {len(keep)} genes given is in the file (the genes "
                                 "option)")
    if not rows:
        return refused(filename, "the file has a header but no row could be read" +
                       (f" ({out.rejected[0].reason})" if out.rejected else ""))
    key = "segments" if lay["kind"] == "segment" else "copy_number"
    base = os.path.basename(filename)
    if named and not sample:
        out.notes.append(FROM_FILE.format(named[:40]))
    what = "segments" if key == "segments" else "genes"
    details = {"sample": sample or named or "", "assay": lay["assay"], "variants": [],
               key: rows, "rejected": len(out.rejected), **extra}
    if keep and key == "copy_number":
        details["panel"] = sorted({r["gene"] for r in rows})
    out.entries.append(Entry(
        kind="sequencing", name=sample or named or "sample not named in the file",
        result=f"{len(rows):,} {what}", date=when, workbench="sequencing",
        source=f"{KEY}: {base}" if base else KEY, details=details))
    return out


def _rows(lines: list[str], sep: str, lay: dict, first: int, keep) -> tuple:
    """(rows, a Result holding the refusals, the sample the file names)."""
    out, rows, seen, blank, ids = Result(), [], {}, [], set()
    segment = lay["kind"] == "segment"
    cap = MAX_SEGMENTS if segment else MAX_GENES
    for n, line in enumerate(lines, start=first):
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split(sep)
        if not segment and keep is not None and _at(cells, lay["gene"]).upper() not in keep:
            continue  # left out by the genes option, before the cap is counted
        sid = _at(cells, lay.get("id"))
        if sid:
            ids.add(sid[:64])
            if len(ids) > 1:
                both = ", ".join(sorted(ids))[:40]
                raise ValueError(f"the file holds more than one sample ({both}): import one "
                                 "sample at a time")
        row, why = (_segment if segment else _gene)(cells, lay, sep)
        if why == "blank":
            blank.append(n)
            continue
        if why:
            out.rejected.append(Rejected(f"line {n}", why))
            continue
        if "gene" in row:
            if row["gene"] in seen:
                out.rejected.append(Rejected(f"line {n}", f"{row['gene'][:40]} repeats line "
                                                          f"{seen[row['gene']]}"))
                continue
            seen[row["gene"]] = n
        rows.append(row)
        if len(rows) > cap:
            raise ValueError(f"more than {cap:,} segments: keep the segments you need first"
                             if segment else
                             f"more than {cap:,} genes: keep the genes you need with the genes "
                             "option")
    if blank:
        out.rejected.append(Rejected(f"{len(blank):,} rows (first at line {blank[0]})",
                                     "no value given"))
    return rows, out, lay.get("named") or (next(iter(ids)) if ids else "")


def _at(cells: list[str], i) -> str:
    return _unquote(cells[i]) if i is not None and i < len(cells) else ""


def _segment(cells: list[str], lay: dict, sep: str) -> tuple:
    c, s, e = chrom(_at(cells, lay["chrom"])), _at(cells, lay["start"]), _at(cells, lay["end"])
    raw = _at(cells, lay["log2"] if "log2" in lay else lay["copies"])
    if raw.lower() in BLANK:
        return None, "blank"
    if not c or len(c) > 10:
        return None, "no chromosome"
    if not (_POSITION.fullmatch(s) and _POSITION.fullmatch(e)):
        return None, f"start {s[:20]!r} and end {e[:20]!r} are not positions"
    start, end = int(s), int(e)
    if not 1 <= start <= end:
        return None, f"start {start} after end {end} (or below 1)"
    x = _value(raw, sep)
    if x is None or ("copies" in lay and x < 0):
        what = "log2 ratio" if "log2" in lay else "copy number of 0 or more"
        return None, f"{raw[:40]!r} is not a {what}"
    return {"chrom": c, "start": start, "end": end,
            "log2" if "log2" in lay else "copies": x}, ""


def _gene(cells: list[str], lay: dict, sep: str) -> tuple:
    gene = _at(cells, lay["gene"])
    raw = _at(cells, lay["copies"] if "copies" in lay else lay["call"])
    if not gene or len(gene) > 40:
        return None, "no gene symbol (or one over 40 characters)"
    if raw.lower() in BLANK:
        return None, "blank"
    x = _value(raw, sep)
    row = {"gene": gene}
    if "copies" in lay:
        if x is None or x < 0:
            return None, f"{gene[:20]}: copy number {raw[:20]!r} is not a number of 0 or more"
        row["copies"] = x
        c, s = chrom(_at(cells, lay.get("chrom"))), _at(cells, lay.get("start"))
        if c:
            row["chrom"] = c[:10]
        if _POSITION.fullmatch(s) and int(s) >= 1:
            row["start"] = int(s)
    else:
        if x is None or x != int(x) or not -2 <= x <= 2:
            return None, f"{gene[:20]}: call {raw[:20]!r} is not a whole number from -2 to 2"
        row["call"] = int(x)
    return row, ""


def _accepts(filename: str, head: bytes) -> bool:
    name, low = filename.lower(), bytes(head[:4096]).lower()
    return (name.endswith((".seg", ".seg.txt", ".seg.gz", ".cna.txt"))
            or b"seg.mean" in low or b"segment_mean" in low
            or (b"copy_number" in low and (b"chromosome" in low or b"gene_name" in low))
            or (low.lstrip(b"#\"'").startswith(b"hugo_symbol")
                and b"variant_classification" not in low))


ADAPTER = register(Adapter(
    KEY, "Copy number (segments or gene level)", _accepts, read, example=EXAMPLE,
    example_name="tumor.seg",
    about="a segment file (IGV/DNAcopy SEG, GDC segments, GDC ASCAT) or a gene-level table (GDC "
          "gene level, cBioPortal discrete calls), plain or gzip: one copy-number entry for one "
          "sample",
    options=(
        Option("date", "Date", "date"),
        Option("sample", "Sample name (empty: the file's)"),
        Option("sample_type", "Sample type", "choice", SAMPLE_TYPES,
               help="empty: not stated (never read as tissue)"),
        Option("purity", "Tumor purity (a fraction, 0 to 1)", "number",
               help="the share of tumor cells in the sample; 0.6 for 60%"),
        Option("ploidy", "Tumor ploidy", "number", help="above 0, at most 10"),
        Option("estimates_source", "Method behind purity and ploidy",
               help="ABSOLUTE, ASCAT, a pathologist's estimate"),
        Option("genes", "Keep only these genes (a gene-level table)", "genes",
               help="comma separated; the genes kept are recorded as the test's panel"))))
