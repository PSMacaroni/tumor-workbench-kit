"""Sequencing results: an annotated VCF (VEP's CSQ or SnpEff's ANN) or a MAF, plain or gzip, as
one sequencing entry holding its protein-altering variants. ``panel=None`` (or an empty panel)
keeps every gene and writes the panel as not stated; a set keeps that panel. Each record not kept
is refused with the reason and counted in ``details["rejected"]``; ``details["counts"]`` holds the
records read, those that passed the caller's filters and the protein-altering ones kept. A VCF
keeps PASS calls only; a MAF is taken as filtered by its pipeline. Genes and protein changes are
read from the annotation, never called here.

Read counts: a VCF's FORMAT ``AD`` (ref,alt) and ``DP`` of the tumor column (else ``AF``, a
fraction); the tumor column is the only sample, else the ``tumor_sample`` option, else the
``##tumor_sample=`` header. A MAF's ``t_alt_count`` with ``t_depth``, else ``t_ref_count +
t_alt_count``. Adapted from MuFFLe++ ``parse_variants``, ``_vcf``, ``_pick``, ``_maf``,
``short_change`` and ``_unzip``.
"""

from __future__ import annotations

import gzip
import io
import os
import re
import zlib

from tumorkit.intake import (
    MAX_BYTES,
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
from tumorkit.model import MAX_READS, SAMPLE_TYPES, Entry, finite

KEY = "variants"
MAX_RECORDS = 20_000
# Sequence Ontology consequences that change the protein (MuFFLe++ data/tcga.py)
PROTEIN_ALTERING = {"missense_variant", "stop_gained", "frameshift_variant", "inframe_deletion",
                    "inframe_insertion", "splice_acceptor_variant", "splice_donor_variant",
                    "start_lost", "stop_lost", "protein_altering_variant"}
MAF_ALTERING = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
                "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site",
                "Nonstop_Mutation"}
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
       "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*",
       "Sec": "U", "Xaa": "X"}
ANN_FIELDS = {"gene": 3, "consequence": 1, "hgvsp": 10}  # SnpEff's fixed ANN layout
CSQ_NEEDS = ("SYMBOL", "Consequence", "HGVSp")
VCF_COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
STRELKA = ("TIR", "TAR", "AU", "CU", "GU", "TU")  # tier counts, not read
# the names of each build that a reference path or a MAF's NCBI_Build holds; a value holding
# names of both, or of neither, is not stored ("v1.38/hg19.fa" holds only a GRCh37 name). "v37"
# alone names no build (GENCODE v37 is a GRCh38 release): only 1000 Genomes' "g1k_v37" does
BUILD_NAMES = {"GRCh37": r"grch37|hg19|b37|hs37(?:d5)?|assembly19|g1k_v37",
               "GRCh38": r"grch38|hg38|hs38(?:dh)?|assembly38"}  # each a whole token, or two
BLANK_BUILD = ("", ".", "na", "n/a", "none", "null", "unknown", "-")
_PLAIN_NUMBER = re.compile(r"[-+]?(?:[0-9]{1,15}(?:\.[0-9]{0,15})?|\.[0-9]{1,15})"
                           r"(?:[eE][-+]?[0-9]{1,3})?")
EXAMPLE = (b"#Synthetic example, written by hand; not a real patient's calls.\n"
           b"Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\tt_alt_count"
           b"\tt_depth\n"
           b"ESR1\tMissense_Mutation\tp.Y537S\tSYNTHETIC-EXAMPLE-T1\t18\t160\n"
           b"PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-EXAMPLE-T1\t41\t150\n")


def short_change(hgvsp: str) -> str | None:
    """A protein change in short form: "ENSP…:p.His1047Arg" → "p.H1047R", "p.(Lys103AsnfsTer5)"
    → "p.K103Nfs*5"; None for a synonymous, unknown or empty change."""
    p = hgvsp.split(":")[-1].strip().removeprefix("p.").strip("()")
    if p in ("", ".", "-", "?", "0") or "=" in p or "%3D" in p:
        return None
    return "p." + re.sub("|".join(AA3), lambda m: AA3[m.group()], p)


def build_name(text) -> str:
    """"GRCh37" or "GRCh38" from a reference path or a build name (hg19, b37, hs37, g1k_v37,
    assembly19; hg38, hs38, assembly38; a bare 37 or 38); "" for a blank value, one that names
    both builds or neither (``build_note`` says which)."""
    found = _builds(text)
    return found[0] if len(found) == 1 else ""


def _builds(text) -> list[str]:
    """The builds whose names a value holds as whole tokens ("ab37c" holds none), or as two
    tokens side by side ("g1k_v37")."""
    t = str(text or "").strip()[:300].lower()
    if t in ("37", "38"):
        return [f"GRCh{t}"]
    tokens = re.split(r"[^a-z0-9]+", t)
    tokens += [f"{a}_{b}" for a, b in zip(tokens, tokens[1:], strict=False)]
    return [name for name, pattern in BUILD_NAMES.items()
            if any(re.fullmatch(pattern, tok) for tok in tokens)]


def build_note(text) -> str:
    """A note for a stated build that is not stored; "" when there is nothing to say."""
    raw = str(text or "").strip()
    found = _builds(raw)
    if raw.lower() in BLANK_BUILD or len(found) == 1:
        return ""
    if len(found) > 1:
        return (f"the genome build {raw[:40]!r} names both GRCh37 and GRCh38: none is "
                "stored")
    return (f"the genome build {raw[:40]!r} is not GRCh37 or GRCh38 by its name: it is not "
            "stored")


def decimal(text) -> float | None:
    """A plain number as it stands, the dot always a decimal point ("1.234" is 1.234); None for
    anything else (text, "1_0", "nan", a value too large for a float)."""
    t = str(text).strip()
    if not _PLAIN_NUMBER.fullmatch(t):
        return None
    x = float(t)
    return x if finite(x) else None


def unzip(data: bytes) -> str:
    """The text, gunzipped when it is gzip (read no further than the size limit)."""
    check_size(data)
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.GzipFile(fileobj=io.BytesIO(data)).read(MAX_BYTES + 1)
        except (OSError, EOFError, zlib.error):
            raise ValueError("not a readable gzip file") from None
        check_size(data, what="file once unzipped")
    return decode(data)


def _options(sample_type, site, territory_mb, tumor_sample) -> dict:
    """The options as details keys; raises ValueError with the reason for one that is wrong."""
    out = {}
    if sample_type not in (None, ""):
        if sample_type not in SAMPLE_TYPES:
            raise ValueError(f"sample type {str(sample_type)[:40]!r} is not one of "
                             f"{', '.join(SAMPLE_TYPES)}")
        out["sample_type"] = sample_type
    if site not in (None, ""):
        if not isinstance(site, str):
            raise ValueError("the site must be text")
        out["site"] = site.strip()[:120]
    if territory_mb not in (None, ""):
        try:
            mb = float(territory_mb)
        except (TypeError, ValueError, OverflowError):
            mb = float("nan")
        if not (finite(mb) and mb > 0):
            raise ValueError(f"territory {str(territory_mb)[:40]!r} is not a number of megabases "
                             "above 0")
        out["territory_mb"] = mb
    if tumor_sample is not None and not isinstance(tumor_sample, str):
        raise ValueError("the tumor sample must be text")
    return out


def read(data, *, filename="", file=None, panel=None, date=None, day=None, month=None,
         sample="", sample_type="", site="", territory_mb=None, tumor_sample="") -> Result:
    """One sequencing entry, each record not kept refused with its row (the line in the file).
    A plasma sample opens the ctDNA workbench."""
    try:
        when = resolve_when(file, date=date, day=day, month=month)
        extra = _options(sample_type, site, territory_mb, tumor_sample)
        lines = unzip(data).splitlines()
        vcf = bool(lines) and lines[0].startswith("##fileformat=VCF")
        keep = set(panel) if panel else None  # an empty panel is not stated: every gene
        got = (_vcf(lines, keep, (tumor_sample or "").strip()) if vcf else _maf(lines, keep))
    except ValueError as err:
        return refused(filename, str(err))
    rows = got["rows"]
    if not rows:
        return refused(filename, "the file has a header but no variant records")
    out, seen, kept = Result(notes=list(got["notes"])), {}, []
    for r in rows:
        if "reason" not in r and r["variant"] in seen:
            r = {"row": r["row"],
                 "reason": f"{r['variant'][:40]} repeats row {seen[r['variant']]}"}
        if "reason" in r:
            out.rejected.append(Rejected(f"row {r['row']}", r["reason"]))
            continue
        seen[r["variant"]] = r["row"]
        kept.append({k: r[k] for k in ("gene", "change", "consequence", "vaf", "alt", "depth")})
    base, fmt, named = os.path.basename(filename), "VCF" if vcf else "MAF", got["named"]
    details = {"sample": sample or named or "", "assay": f"{fmt} file",
               "panel": None if keep is None else sorted(keep), "variants": kept,
               "rejected": len(out.rejected),
               "counts": {"records": got["records"], "passed": got["passed"],
                          "protein_altering": got["altering"], "filtered": got["filtered"]},
               **extra}
    if got["build"]:
        details["genome_build"] = got["build"]
    if named and not sample:
        out.notes.append(f"the sample name {named[:40]!r} came from the file: check that it is "
                         "not a patient identifier")
    out.entries.append(Entry(
        kind="sequencing", name=sample or named or "sample not named in the file",
        result=", ".join(f"{v['gene']} {v['change']}" for v in kept)
        or "no protein-altering variant kept", date=when,
        workbench="ctdna" if extra.get("sample_type") == "plasma" else "sequencing",
        source=f"{KEY}: {base}" if base else KEY, details=details))
    return out


def _int(text):
    """A read count from a VCF or MAF cell: a whole number from 0 to MAX_READS, written plain or
    with a ".0" a spreadsheet adds ("30.0" is 30), else None."""
    t = re.sub(r"\.0+$", "", str(text).strip())
    ok = t.isascii() and t.isdecimal() and len(t) <= 10  # isdigit passes a superscript two
    return int(t) if ok and int(t) <= MAX_READS else None


def _tumor_column(lines: list[str], samples: list[str], named: str) -> int | None:
    """The index of the tumor sample among the VCF's sample columns; None with no columns."""
    if named:
        if named not in samples:
            raise ValueError(f"the tumor sample {named[:40]!r} is not a column of the VCF "
                             f"({', '.join(samples)[:40] or 'none'})")
        return samples.index(named)
    if len(samples) <= 1:
        return 0 if samples else None
    stated = next((ln.split("=", 1)[1].strip() for ln in lines
                   if ln.startswith("##tumor_sample=")), "")
    if stated in samples:
        return samples.index(stated)
    raise ValueError(f"the VCF holds {len(samples)} samples ({', '.join(samples)[:40]}): name "
                     "the tumor sample (option tumor_sample)")


def _reads(fmt: str, cell: str, alts: str, notes: set) -> tuple:
    """(alt, depth, vaf, reason): the tumor column's read counts, or the allele fraction AF,
    or why the record is refused; Nones when the column states none."""
    keys, vals = fmt.split(":"), cell.split(":")
    value = dict(zip(keys, vals, strict=False))
    if "," in alts:
        notes.add("multi-allelic records: their read counts are not read")
        return None, None, None, None
    ad = value.get("AD", ".")
    if ad not in ("", "."):
        parts = [_int(x) for x in ad.split(",")]
        if len(parts) != 2 or None in parts:
            return None, None, None, f"AD {ad[:40]!r} is not two read counts (ref,alt)"
        depth = _int(value["DP"]) if value.get("DP", ".") not in ("", ".") else sum(parts)
        alt = parts[1]
        if depth is None or depth == 0 or alt > depth:
            return None, None, None, (f"read counts {alt} of {depth}: an allele fraction needs "
                                      "0 to depth alt reads and a depth above 0")
        return alt, depth, None, None
    af = value.get("AF", ".")
    if af not in ("", "."):
        x = decimal(af)
        if x is None:
            return None, None, None, f"AF {af[:40]!r} is not a number"
        if not 0 <= x <= 1:
            return None, None, None, (f"AF {af[:40]} is outside 0 to 1: a VCF's AF is a "
                                      "fraction (the column may be in percent)")
        return None, None, round(x, 4), None
    if any(k in keys for k in STRELKA):
        notes.add("Strelka tier counts (TIR/TAR, AU/CU/GU/TU) are not read: allele fractions "
                  "left empty")
    return None, None, None, None


def _vcf(lines: list[str], panel: set[str] | None, tumor_sample: str) -> dict:
    csq = next((ln for ln in lines if ln.startswith("##INFO=<ID=CSQ,")), None)
    if csq:
        fmt = csq.split("Format: ")[-1].split('"')[0].split("|")
        missing = [f for f in CSQ_NEEDS if f not in fmt]
        if missing:
            raise ValueError(f"the VCF's CSQ annotation lacks {', '.join(missing)}: run VEP with "
                             "--symbol and --hgvs")
        key, idx = "CSQ", {"gene": fmt.index("SYMBOL"), "consequence": fmt.index("Consequence"),
                           "hgvsp": fmt.index("HGVSp")}
        canonical = fmt.index("CANONICAL") if "CANONICAL" in fmt else None
    elif any(ln.startswith("##INFO=<ID=ANN,") for ln in lines):
        key, idx, canonical = "ANN", ANN_FIELDS, None
    else:
        raise ValueError("the VCF carries no gene annotation: annotate it with VEP (INFO CSQ with "
                         "SYMBOL and HGVSp) or SnpEff (INFO ANN) first")
    head = next((n for n, ln in enumerate(lines) if ln.startswith("#CHROM")), None)
    if head is None or lines[head].split("\t")[:8] != VCF_COLUMNS:
        raise ValueError("the VCF has no tab-separated header line " + " ".join(VCF_COLUMNS))
    samples = lines[head].split("\t")[9:]
    col = _tumor_column(lines[:head], samples, tumor_sample)
    reference = next((ln.split("=", 1)[1] for ln in lines[:head]
                      if ln.startswith("##reference=")), "")
    out, notes, records, passed, altering = [], set(), 0, 0, 0
    for n, line in enumerate(lines[head + 1:], start=head + 2):
        if not line.strip():
            continue
        records += 1
        if records > MAX_RECORDS:
            raise ValueError(f"more than {MAX_RECORDS:,} variant records: filter the file first")
        f = line.split("\t")
        if len(f) < 8:
            out.append({"row": n, "reason": "fewer than the 8 VCF columns"})
            continue
        if f[6] not in ("PASS", "."):
            out.append({"row": n, "reason": f"FILTER is {f[6][:40]}: only PASS calls are kept"})
            continue
        passed += 1
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        if key not in info:
            out.append({"row": n, "reason": f"no {key} annotation on this record"})
            continue
        anns = [{"gene": p[idx["gene"]], "consequence": p[idx["consequence"]],
                 "hgvsp": p[idx["hgvsp"]],
                 "canonical": canonical is not None and p[canonical:canonical + 1] == ["YES"]}
                for p in (a.split("|") for a in info[key].split(","))
                if len(p) > max(idx.values())]
        # the burden counts passed protein-altering calls of any gene: before the panel filter
        altering += any(set(a["consequence"].split("&")) & PROTEIN_ALTERING for a in anns)
        alt = depth = vaf = reason = None
        if col is not None and len(f) > 9 + col:
            alt, depth, vaf, reason = _reads(f[8], f[9 + col], f[4], notes)
        if reason:
            out.append({"row": n, "reason": reason})
            continue
        out.append(_pick(n, anns, panel, alt, depth, vaf))
    named = samples[col] if col is not None else ""
    notes |= {build_note(reference)} - {""}
    return {"named": named, "rows": out, "records": records, "passed": passed,
            "altering": altering, "build": build_name(reference), "notes": sorted(notes),
            "filtered": True}


def _pick(n: int, anns: list[dict], panel: set[str] | None, alt, depth, vaf=None) -> dict:
    """A record's variant: its first protein-altering annotation (on the panel, when there is one)
    with a protein change, the canonical transcript first; else the reason it is not kept."""
    genes = list(dict.fromkeys(a["gene"] for a in anns if a["gene"]))
    on = [a for a in anns if a["gene"] and (panel is None or a["gene"] in panel)]
    if not genes:
        return {"row": n, "reason": "no gene in the annotation"}
    if not on:
        return {"row": n, "reason": f"{', '.join(genes)[:40]}: not on the panel "
                                    f"({', '.join(sorted(panel))[:40]})"}
    altering = [a for a in on if set(a["consequence"].split("&")) & PROTEIN_ALTERING]
    if not altering:
        return {"row": n, "reason": f"{on[0]['gene'][:20]} "
                                    f"{on[0]['consequence'][:20] or 'no consequence'}"
                                    ": not protein-altering"}
    named = sorted((a for a in altering if short_change(a["hgvsp"])),
                   key=lambda a: not a["canonical"])
    if not named:
        return {"row": n, "reason": f"{altering[0]['gene'][:40]}: no protein change (HGVSp) in the "
                                    "annotation"}
    a, change = named[0], short_change(named[0]["hgvsp"])
    vaf = round(alt / depth, 4) if alt is not None and depth else vaf
    return {"row": n, "gene": a["gene"], "change": change, "variant": f"{a['gene']} {change}",
            "consequence": a["consequence"], "vaf": vaf, "alt": alt, "depth": depth}


def _maf_reads(r: dict) -> tuple:
    """(alt, depth): ``t_depth``, else ``t_ref_count + t_alt_count``; (None, None) when the
    columns are absent or empty; a count that is not a whole number gives (-1, depth)."""
    raw_alt = r.get("t_alt_count", "").strip()
    if raw_alt in ("", "NA", "."):
        return None, None
    alt = _int(raw_alt)
    raw, ref = r.get("t_depth", "").strip(), r.get("t_ref_count", "").strip()
    if raw not in ("", "NA", "."):
        depth = _int(raw)
    elif ref not in ("", "NA", "."):
        depth = None if _int(ref) is None or alt is None else _int(ref) + alt
    else:
        return None, None  # no depth column: the allele fraction is not stated
    return (-1 if alt is None else alt), depth


def _maf(lines: list[str], panel: set[str] | None) -> dict:
    body = [(n, ln) for n, ln in enumerate(lines, start=1) if ln.strip() and ln[0] != "#"]
    head = body[0][1].split("\t") if body else []
    hgvsp = "HGVSp_Short" if "HGVSp_Short" in head else "HGVSp"
    missing = [c for c in ("Hugo_Symbol", "Variant_Classification", hgvsp) if c not in head]
    if missing:
        raise ValueError("neither a VCF (its first line is ##fileformat=VCF) nor a MAF: missing "
                         f"column(s) {', '.join(missing)} (a tab-separated GDC or cBioPortal MAF)")
    if len(body) - 1 > MAX_RECORDS:
        raise ValueError(f"more than {MAX_RECORDS:,} variant records: filter the file first")
    records = [(n, dict(zip(head, ln.split("\t"), strict=False))) for n, ln in body[1:]]
    samples = sorted({r.get("Tumor_Sample_Barcode", "") for _, r in records} - {""})
    if len(samples) > 1:
        raise ValueError(f"the MAF holds {len(samples)} tumor samples ({', '.join(samples)[:40]}"
                         "): import one sample's calls at a time")
    filtered = "FILTER" in head  # read by the VCF route's rule: PASS or "." passed
    out, passed, altering = [], 0, 0
    for n, r in records:
        cls, gene = r.get("Variant_Classification", ""), r.get("Hugo_Symbol", "")
        if filtered:
            value = r.get("FILTER", "").strip()
            if value not in ("PASS", "."):
                out.append({"row": n, "reason": f"FILTER is {value[:40] or 'empty'}: only PASS "
                                                "calls are kept"})
                continue
        passed += 1
        altering += cls in MAF_ALTERING
        alt, depth = _maf_reads(r)
        if alt is not None and (depth is None or depth == 0 or not 0 <= alt <= depth):
            # the cells as written (alt -1 above is an internal mark, never shown)
            given = r.get("t_depth", "").strip() or (
                f"{r.get('t_ref_count', '').strip()[:20]} ref")
            out.append({"row": n, "reason": f"read counts {r.get('t_alt_count', '').strip()[:20]}"
                                            f" of {given[:20]}: an allele fraction needs 0 to "
                                            "depth alt reads and a depth above 0"})
            continue
        # a MAF classifies the variant itself: map its protein-altering classes onto one
        # protein-altering consequence, so _pick applies the same panel and HGVSp checks
        row = _pick(n, [{"gene": gene, "hgvsp": r.get(hgvsp, ""), "canonical": True,
                         "consequence": "missense_variant" if cls in MAF_ALTERING else cls}],
                    panel, alt, depth)
        out.append(row | {"consequence": cls} if "variant" in row else row)
    stated = next((r.get("NCBI_Build", "").strip() for _, r in records
                   if r.get("NCBI_Build", "").strip().lower() not in BLANK_BUILD), "")
    notes = [x for x in (build_note(stated),) if x]
    if not filtered:
        notes.append("the MAF has no FILTER column: every record is counted as passed")
    return {"named": samples[0] if samples else "", "rows": out, "records": len(records),
            "passed": passed, "build": build_name(stated), "notes": notes,
            "altering": altering, "filtered": filtered}


def _accepts(filename: str, head: bytes) -> bool:
    name = filename.lower()
    return (name.endswith((".vcf", ".vcf.gz", ".maf", ".maf.gz", ".maf.txt"))
            or head.startswith(b"##fileformat=VCF")
            or (b"Hugo_Symbol" in head and b"Variant_Classification" in head))


ADAPTER = register(Adapter(
    KEY, "Sequencing results (VCF or MAF)", _accepts, read, example=EXAMPLE,
    example_name="tumor.maf",
    about="an annotated VCF (VEP or SnpEff) or a MAF, plain or gzip: one sequencing entry with "
          "its protein-altering variants and read counts; every gene kept unless a panel is "
          "given",
    options=(
        Option("sample_type", "Sample type", "choice", SAMPLE_TYPES,
               help="empty: not stated (never read as tissue); plasma opens the ctDNA workbench"),
        Option("site", "Body site of the sample"),
        Option("territory_mb", "Territory the assay covers (megabases)", "number",
               help="for a burden rate; an assay named as an exome is read as 38 Mb"),
        Option("tumor_sample", "Tumor sample column (a VCF with several samples)"))))
