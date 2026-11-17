"""Serial plasma (ctDNA) results as a CSV: one row per tracked variant per blood draw. The rows
of one date become one sequencing entry with ``sample_type`` plasma, for the ctDNA workbench:
``tracked`` holds every variant the row says was looked for, ``variants`` the detected ones.

Columns: ``date``, ``day`` or ``month``; ``gene``; ``change`` (``H1047R``, ``p.His1047Arg`` and
``p.H1047R`` are all stored as ``p.H1047R``; a coding change such as ``c.1234+1G>A`` is kept);
``vaf``; optionally ``alt``, ``depth``, ``detected`` (yes or no), ``detection_limit``, ``assay``
and ``tumor_fraction``. ``vaf``, ``detection_limit`` and ``tumor_fraction`` are fractions (0.005
is 0.5%) unless the header says percent (``vaf_percent``, ``vaf %``, ``vaf pct``): then the value
is divided by 100. A cell written ``0.4%`` is percent whatever its column; a value written
``<0.1%`` is not detected, below a limit of 0.001. Comma, semicolon or tab separated; lines
starting with ``#`` before the header are skipped.

Importing one file twice with a different default detection limit gives two entries per date:
``ingest`` compares whole details, and the limit is part of them.
"""

from __future__ import annotations

import csv
import io
import math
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
from tumorkit.model import MAX_READS, Entry, show_date

KEY = "ctdna_csv"
MAX_ROWS = 5_000
COLUMNS = {"date": "date", "day": "day", "month": "month", "gene": "gene", "hugo symbol": "gene",
           "change": "change", "protein change": "change", "hgvsp": "change",
           "amino acid change": "change", "vaf": "vaf", "af": "vaf", "allele fraction": "vaf",
           "variant allele fraction": "vaf", "variant allele frequency": "vaf", "alt": "alt",
           "alt reads": "alt", "alt count": "alt", "depth": "depth", "total depth": "depth",
           "detected": "detected", "detection limit": "detection_limit",
           "limit of detection": "detection_limit", "lod": "detection_limit", "assay": "assay",
           "tumor fraction": "tumor_fraction", "tumour fraction": "tumor_fraction",
           "ctdna fraction": "tumor_fraction"}
FRACTIONS = ("vaf", "detection_limit", "tumor_fraction")
PERCENT_WORDS = ("%", "percent", "pct")
YES, NO = ("yes", "y", "true", "1", "detected"), ("no", "n", "false", "0", "not detected", "nd")
_GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.\-]{0,29}")
# the contract's change forms: short protein with one-letter amino acids, or a coding change
_PROTEIN = re.compile(r"p\.[A-Z*]\d{1,6}(?:_[A-Z*]\d{1,6})?(?:[A-Z*]|del|ins|dup|fs|ext)"
                      r"(?:[A-Z*]|del|ins|dup|fs|ext|\d)*")
_CODING = re.compile(r"c\.[-*]?\d{1,7}(?:[+-]\d{1,6})?(?:_[-*]?\d{1,7}(?:[+-]\d{1,6})?)?"
                     r"(?:[ACGT]>[ACGT]|delins[ACGT]+|del[ACGT]*|ins[ACGT]+|dup[ACGT]*)")
EXAMPLE = b"""# Synthetic example, written by hand; not a real patient's results.
date,gene,change,vaf,alt,depth,detection_limit,tumor_fraction,assay
2025-06-10,PIK3CA,p.H1047R,0.004,20,5000,0.001,0.01,Synthetic plasma panel
2025-06-10,GATA3,p.M294K,<0.1%,0,5000,0.001,0.01,Synthetic plasma panel
2025-06-10,ESR1,p.Y537S,<0.1%,0,5000,0.001,0.01,Synthetic plasma panel
2025-06-10,DNMT3A,p.R882H,0.011,55,5000,0.001,0.01,Synthetic plasma panel
2025-09-09,PIK3CA,p.H1047R,0.009,45,5000,0.001,0.015,Synthetic plasma panel
2025-09-09,GATA3,p.M294K,0.003,15,5000,0.001,0.015,Synthetic plasma panel
2025-09-09,ESR1,p.Y537S,<0.1%,0,5000,0.001,0.015,Synthetic plasma panel
2025-09-09,DNMT3A,p.R882H,0.012,60,5000,0.001,0.015,Synthetic plasma panel
2025-12-09,PIK3CA,p.H1047R,0.021,105,5000,0.001,0.035,Synthetic plasma panel
2025-12-09,GATA3,p.M294K,0.008,40,5000,0.001,0.035,Synthetic plasma panel
2025-12-09,ESR1,p.Y537S,0.006,30,5000,0.001,0.035,Synthetic plasma panel
2025-12-09,DNMT3A,p.R882H,0.010,50,5000,0.001,0.035,Synthetic plasma panel
2026-04-21,PIK3CA,p.H1047R,0.008,40,5000,0.001,0.012,Synthetic plasma panel
2026-04-21,GATA3,p.M294K,0.002,10,5000,0.001,0.012,Synthetic plasma panel
2026-04-21,ESR1,p.Y537S,0.003,15,5000,0.001,0.012,Synthetic plasma panel
2026-04-21,DNMT3A,p.R882H,0.011,55,5000,0.001,0.012,Synthetic plasma panel
"""


def _head(text: str) -> tuple[str | None, bool]:
    """(the column a header names, whether it says percent)."""
    words = (text.lower().replace("%", " % ").replace("_", " ").replace("(", " ")
             .replace(")", " ").split())
    pct = any(w in PERCENT_WORDS for w in words)
    name = COLUMNS.get(" ".join(w for w in words if w not in PERCENT_WORDS))
    return (name, pct) if not pct or name in FRACTIONS else (None, False)


def change_form(text: str) -> str | None:
    """A change in the contract's form (``p.H1047R``, or a coding ``c.`` change), or None when it
    cannot be brought to one."""
    from tumorkit.intake.variants import short_change  # being rewritten: import on use

    t = text.strip()
    if len(t) > 60:
        return None
    if t.startswith("c."):
        return t if _CODING.fullmatch(t) else None
    try:
        short = short_change(t)
    except Exception:  # noqa: BLE001  another module's helper must not break a row
        return None
    return short if isinstance(short, str) and _PROTEIN.fullmatch(short) else None


def _fraction(cell: str, pct: bool, sep: str, name: str) -> tuple[float, bool]:
    """(the value as a fraction, whether it was written ``<x``). Raises ValueError with the
    reason."""
    t = cell.strip()
    below = t[:1] in ("<", "≤")
    t = t.lstrip("<≤=").strip()
    if t.endswith("%"):
        t, pct = t[:-1].strip(), True
    try:
        x = float(number(t, sep))
    except ValueError as err:
        msg = str(err)
        raise ValueError(f"{name} {msg}" if "separator" in msg else
                         f"{name} {cell[:40]!r} is not a number") from None
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"{name} {cell[:40]!r} is not a number of 0 or more")
    if pct:
        if x > 100:
            raise ValueError(f"{name} {cell[:40]!r} is above 100 percent")
        return x / 100, below
    if x > 1:
        raise ValueError(f"{name} {cell[:40]!r} is above 1: this column holds fractions (0.005 "
                         f"is 0.5%); if it holds percent, name it {name}_percent")
    return x, below


def _reads(cell: str, sep: str, name: str) -> int | None:
    if not cell:
        return None
    try:
        t = number(cell, sep)
    except ValueError as err:
        raise ValueError(f"{name} {err}") from None
    if not t.isdigit() or int(t) > MAX_READS:
        raise ValueError(f"{name} {cell[:40]!r} is not a whole number of reads from 0 to "
                         f"{MAX_READS:,}")
    return int(t)


def read(data, *, filename="", file=None, assay="", detection_limit=None, sample="") -> Result:
    """One plasma sequencing entry per date; refused rows say their row (the header is row 1)
    and why."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    default = detection_limit
    if default is not None and not (isinstance(default, (int, float))
                                    and not isinstance(default, bool)
                                    and math.isfinite(default) and 0 < default < 1):
        return refused(filename, f"the detection limit option {str(default)[:40]!r} is not a "
                                 "fraction above 0 and below 1 (0.001 is 0.1%)")
    text, sep = header(decode(data))
    try:
        rows = list(csv.reader(io.StringIO(text), delimiter=sep))
    except csv.Error as err:
        return refused(filename, f"not a readable CSV ({err})")
    head = rows[0] if rows else []
    cols = [_head(h) for h in head]
    names = [c for c, _ in cols]
    need = [c for c in ("gene", "change") if c not in names]
    if not {"date", "day", "month"} & set(names):
        need.insert(0, "date, day or month")
    if not {"vaf", "detected"} & set(names):
        need.append("vaf (or vaf_percent) or detected")
    if need:
        return refused(filename, f"missing column(s): {', '.join(need)}. Expected: date (or day "
                                 "or month), gene, change, vaf or vaf_percent, and optionally "
                                 "alt, depth, detected, detection_limit, assay, tumor_fraction")
    for c in set(names) - {None}:
        if cols.count((c, False)) > 1 or cols.count((c, True)) > 1 or (
                c not in FRACTIONS and names.count(c) > 1):
            return refused(filename, f"the column {c} is given twice")
    if len(rows) - 1 > MAX_ROWS:
        return refused(filename, f"more than {MAX_ROWS:,} rows: split the file")
    out = Result()
    unknown = [h.strip()[:40] for h, (c, _) in zip(head, cols, strict=True) if h.strip() and not c]
    if unknown:
        out.notes.append(f"columns not read: {', '.join(unknown)}")
    pcts = [h.strip()[:40] for h, (_, p) in zip(head, cols, strict=True) if p]
    if pcts:
        out.notes.append(f"read as percent and divided by 100: {', '.join(pcts)}")
    groups: dict = {}
    refused_on: dict = {}  # date -> rows refused for it
    seen_row = False
    for n, raw in enumerate(rows[1:], start=2):
        cells = [(c, p, v.strip()) for (c, p), v in zip(cols, raw, strict=False) if c]
        if not any(v for _, _, v in cells):
            continue
        seen_row = True
        when, reason = _row(cells, n, sep, file, groups, assay, default)
        if reason:
            out.rejected.append(Rejected(f"row {n}", reason))
            if when is not None:
                refused_on[when] = refused_on.get(when, 0) + 1
    if not seen_row:
        return refused(filename, "the CSV has a header but no rows")
    source = f"{KEY}: {os.path.basename(filename)}" if filename else KEY
    for when in sorted(groups):
        g = groups[when]
        if not g["tracked"]:
            continue  # every row of this date was refused
        name = g["assay"] or ""
        label = show_date(file, when) if file is not None else when
        out.entries.append(Entry(
            kind="sequencing", name="Plasma ctDNA" + (f" ({name})" if name else ""),
            result=f"{len(g['variants'])} of {len(g['tracked'])} tracked variants detected",
            date=when, workbench="ctdna", source=source,
            details={"sample": f"{sample.strip() or 'plasma'} {label}", "assay": name,
                     "panel": None, "sample_type": "plasma", "variants": g["variants"],
                     "tracked": g["tracked"], "detection_limit": g["detection_limit"],
                     "tumor_fraction": g["tumor_fraction"],
                     "rejected": refused_on.get(when, 0)}))
    return out


def _row(cells: list, n: int, sep: str, file, groups: dict, assay: str,
         default) -> tuple[str | None, str | None]:
    """Adds the row to its date's group. Returns (its date or None, why it is refused or
    None)."""
    plain = {c: v for c, p, v in cells if c not in FRACTIONS}
    try:
        when = resolve_when(file, date=plain.get("date"), day=plain.get("day"),
                            month=plain.get("month"))
    except ValueError as err:
        return None, str(err)
    if when is None:
        return None, "no date, day or month"
    gene = plain.get("gene", "")
    if not _GENE.fullmatch(gene):
        return when, f"gene {gene[:40]!r} is not a gene symbol"
    change = change_form(plain.get("change", ""))
    if change is None:
        return when, (f"change {plain.get('change', '')[:40]!r} is not a protein change "
                      "(H1047R, p.His1047Arg, p.E746_A750del) or a coding one (c.1234+1G>A)")
    values: dict = {}
    below = False
    for c, p, v in cells:
        if c not in FRACTIONS or not v:
            continue
        try:
            x, under = _fraction(v, p, sep, c)
        except ValueError as err:
            return when, str(err)
        if c in values and not math.isclose(values[c], x, rel_tol=1e-6, abs_tol=1e-12):
            return when, f"the {c} columns disagree ({values[c]:g} and {x:g} as fractions)"
        if under and c != "vaf":
            return when, f"{c} {v[:40]!r}: give a number, not a bound"
        values[c], below = x, below or under
    vaf, limit, tf = values.get("vaf"), values.get("detection_limit"), values.get("tumor_fraction")
    if below:  # "<0.1%": not detected, below that limit
        if limit is not None and not math.isclose(limit, vaf, rel_tol=1e-6):
            return when, f"the vaf is written below {vaf:g}, the row's detection limit is {limit:g}"
        limit, vaf = vaf, None
    if limit is not None and not 0 < limit < 1:
        return when, f"detection_limit {limit:g} is not a fraction above 0 and below 1"
    try:
        alt, depth = _reads(plain.get("alt", ""), sep, "alt"), _reads(plain.get("depth", ""),
                                                                      sep, "depth")
    except ValueError as err:
        return when, str(err)
    if alt is not None and depth is not None and alt > depth:
        return when, f"alt {alt} is more than the depth {depth}"
    said = plain.get("detected", "").lower()
    if said and said not in YES + NO:
        return when, f"detected {plain['detected'][:40]!r} is not yes or no"
    limit = default if limit is None else limit
    if said in YES:
        if below or vaf == 0:
            return when, "detected yes, but the vaf says not detected"
        if vaf is not None and limit is not None and vaf < limit:
            return when, f"detected yes, but the vaf {vaf:g} is below the detection limit {limit:g}"
        detected = True
    elif said:
        if vaf and limit is not None and vaf >= limit:
            return when, (f"detected no, but the vaf {vaf:g} is at or above the detection limit "
                          f"{limit:g}")
        detected = False
    elif below or vaf == 0:
        detected = False
    elif vaf is not None:
        detected = True
    else:
        return when, "give a vaf (or <limit), or detected yes or no"
    g = groups.setdefault(when, {"tracked": [], "variants": [], "rows": {},
                                 "detection_limit": None, "tumor_fraction": None, "assay": None})
    row_assay = " ".join((plain.get("assay") or assay or "").split())
    for key, value in (("detection_limit", limit), ("tumor_fraction", tf), ("assay", row_assay)):
        if value in (None, ""):
            continue
        if g[key] not in (None, "") and g[key] != value:
            return when, (f"{key.replace('_', ' ')} {str(value)[:40]!r} differs from "
                          f"{str(g[key])[:40]!r} given earlier for this date")
    if (gene, change) in g["rows"]:
        first = g["rows"][gene, change]
        return when, f"{gene} {change} is already given for this date (row {first})"
    for key, value in (("detection_limit", limit), ("tumor_fraction", tf), ("assay", row_assay)):
        if value not in (None, ""):
            g[key] = value
    g["rows"][gene, change] = n
    g["tracked"].append({"gene": gene, "change": change})
    if detected:
        g["variants"].append({"gene": gene, "change": change, "consequence": "", "vaf": vaf,
                              "alt": alt, "depth": depth})
    return when, None


def _accepts(filename: str, head: bytes) -> bool:
    text, sep = header(decode(head))
    first = {c for c, _ in map(_head, text.split("\n", 1)[0].split(sep))}
    return (filename.lower().endswith((".csv", ".tsv", ".txt")) and {"gene", "change"} <= first
            and bool({"vaf", "detected"} & first))


ADAPTER = register(Adapter(
    KEY, "ctDNA results (CSV)", _accepts, read, example=EXAMPLE, example_name="ctdna.csv",
    about="one row per tracked variant per blood draw: date, gene, change, allele fraction (a "
          "fraction, or a column named in percent), detected, detection limit, assay, tumor "
          "fraction; each date becomes one plasma sample for the ctDNA workbench",
    options=(Option("assay", "Assay", help="the assay's name, for rows that do not give one"),
             Option("detection_limit", "Detection limit (fraction)", "number",
                    help="for rows that give none; a fraction: 0.001 is 0.1%"),
             Option("sample", "Sample name", help="written before each draw's date"))))
