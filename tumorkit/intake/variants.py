"""Sequencing results: an annotated VCF (VEP's CSQ or SnpEff's ANN) or a MAF, plain or gzip, as
one sequencing entry holding its protein-altering variants. ``panel=None`` keeps every gene; a set
keeps that panel. Each record not kept is refused with the reason and counted in
``details["rejected"]``. A VCF keeps PASS calls only; a MAF is taken as filtered by its pipeline.
Genes and protein changes are read from the annotation, never called here. Adapted from MuFFLe++
``parse_variants``, ``_vcf``, ``_pick``, ``_maf``, ``short_change`` and ``_unzip``.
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
    Rejected,
    Result,
    check_size,
    decode,
    refused,
    register,
    resolve_when,
)
from tumorkit.model import Entry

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


def _unzip(data: bytes) -> str:
    """The text, gunzipped when it is gzip (read no further than the size limit)."""
    check_size(data)
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.GzipFile(fileobj=io.BytesIO(data)).read(MAX_BYTES + 1)
        except (OSError, EOFError, zlib.error):
            raise ValueError("not a readable gzip file") from None
        check_size(data, what="file once unzipped")
    return decode(data)


def read(data, *, filename="", file=None, panel=None, date=None, day=None, month=None,
         sample="") -> Result:
    """One sequencing entry, each record not kept refused with its row (the line in the file)."""
    try:
        when = resolve_when(file, date=date, day=day, month=month)
        lines = _unzip(data).splitlines()
        vcf = bool(lines) and lines[0].startswith("##fileformat=VCF")
        named, rows = (_vcf if vcf else _maf)(lines, None if panel is None else set(panel))
    except ValueError as err:
        return refused(filename, str(err))
    if not rows:
        return refused(filename, "the file has a header but no variant records")
    out, seen, kept = Result(), {}, []
    for r in rows:
        if "reason" not in r and r["variant"] in seen:
            r = {"row": r["row"], "reason": f"{r['variant']} repeats row {seen[r['variant']]}"}
        if "reason" in r:
            out.rejected.append(Rejected(f"row {r['row']}", r["reason"]))
            continue
        seen[r["variant"]] = r["row"]
        kept.append({k: r[k] for k in ("gene", "change", "consequence", "vaf", "alt", "depth")})
    base, fmt = os.path.basename(filename), "VCF" if vcf else "MAF"
    out.entries.append(Entry(
        kind="sequencing", name=sample or named or "sample not named in the file",
        result=", ".join(f"{v['gene']} {v['change']}" for v in kept)
        or "no protein-altering variant kept", date=when, workbench="sequencing",
        source=f"{KEY}: {base}" if base else KEY,
        details={"sample": sample or named or "", "assay": f"{fmt} file",
                 "panel": None if panel is None else sorted(panel), "variants": kept,
                 "rejected": len(out.rejected)}))
    return out


def _vcf(lines: list[str], panel: set[str] | None) -> tuple[str, list[dict]]:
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
    out = []
    for n, line in enumerate(lines[head + 1:], start=head + 2):
        if not line.strip():
            continue
        if len(out) >= MAX_RECORDS:
            raise ValueError(f"more than {MAX_RECORDS:,} variant records: filter the file first")
        f = line.split("\t")
        if len(f) < 8:
            out.append({"row": n, "reason": "fewer than the 8 VCF columns"})
            continue
        if f[6] not in ("PASS", "."):
            out.append({"row": n, "reason": f"FILTER is {f[6]}: only PASS calls are kept"})
            continue
        info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
        if key not in info:
            out.append({"row": n, "reason": f"no {key} annotation on this record"})
            continue
        anns = [{"gene": p[idx["gene"]], "consequence": p[idx["consequence"]],
                 "hgvsp": p[idx["hgvsp"]],
                 "canonical": canonical is not None and p[canonical:canonical + 1] == ["YES"]}
                for p in (a.split("|") for a in info[key].split(","))
                if len(p) > max(idx.values())]
        # ponytail: allele fraction not read from a VCF (callers store it differently)
        out.append(_pick(n, anns, panel, None, None))
    return ", ".join(samples), out


def _pick(n: int, anns: list[dict], panel: set[str] | None, alt, depth) -> dict:
    """A record's variant: its first protein-altering annotation (on the panel, when there is one)
    with a protein change, the canonical transcript first; else the reason it is not kept."""
    genes = list(dict.fromkeys(a["gene"] for a in anns if a["gene"]))
    on = [a for a in anns if a["gene"] and (panel is None or a["gene"] in panel)]
    if not genes:
        return {"row": n, "reason": "no gene in the annotation"}
    if not on:
        return {"row": n, "reason": f"{', '.join(genes)}: not on the panel "
                                    f"({', '.join(sorted(panel))})"}
    altering = [a for a in on if set(a["consequence"].split("&")) & PROTEIN_ALTERING]
    if not altering:
        return {"row": n, "reason": f"{on[0]['gene']} {on[0]['consequence'] or 'no consequence'}"
                                    ": not protein-altering"}
    named = sorted((a for a in altering if short_change(a["hgvsp"])),
                   key=lambda a: not a["canonical"])
    if not named:
        return {"row": n, "reason": f"{altering[0]['gene']}: no protein change (HGVSp) in the "
                                    "annotation"}
    a, change = named[0], short_change(named[0]["hgvsp"])
    vaf = round(alt / depth, 4) if alt is not None and depth else None
    return {"row": n, "gene": a["gene"], "change": change, "variant": f"{a['gene']} {change}",
            "consequence": a["consequence"], "vaf": vaf, "alt": alt, "depth": depth}


def _maf(lines: list[str], panel: set[str] | None) -> tuple[str, list[dict]]:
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
        raise ValueError(f"the MAF holds {len(samples)} tumor samples ({', '.join(samples[:3])}"
                         f"{'…' if len(samples) > 3 else ''}): import one sample's calls at a time")
    out = []
    for n, r in records:
        cls, gene = r.get("Variant_Classification", ""), r.get("Hugo_Symbol", "")
        try:
            alt, depth = int(r["t_alt_count"]), int(r["t_depth"])
        except (KeyError, ValueError):
            alt = depth = None
        if alt is not None and (depth == 0 or not 0 <= alt <= depth):
            out.append({"row": n, "reason": f"read counts {alt} of {depth}: an allele fraction "
                                            "needs 0 to depth alt reads and a depth above 0"})
            continue
        # a MAF classifies the variant itself: map its protein-altering classes onto one
        # protein-altering consequence, so _pick applies the same panel and HGVSp checks
        row = _pick(n, [{"gene": gene, "hgvsp": r.get(hgvsp, ""), "canonical": True,
                         "consequence": "missense_variant" if cls in MAF_ALTERING else cls}],
                    panel, alt, depth)
        out.append(row | {"consequence": cls} if "variant" in row else row)
    return (samples[0] if samples else ""), out


def _accepts(filename: str, head: bytes) -> bool:
    name = filename.lower()
    return (name.endswith((".vcf", ".vcf.gz", ".maf", ".maf.gz", ".maf.txt"))
            or head.startswith(b"##fileformat=VCF") or b"Hugo_Symbol" in head)


ADAPTER = register(Adapter(
    KEY, "Sequencing results (VCF or MAF)", _accepts, read, example=EXAMPLE,
    example_name="tumor.maf",
    about="an annotated VCF (VEP or SnpEff) or a MAF, plain or gzip: one sequencing entry with "
          "its protein-altering variants; every gene kept unless a panel is given"))
