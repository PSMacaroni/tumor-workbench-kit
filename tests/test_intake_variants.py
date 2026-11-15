import gzip

from tumorkit.intake import variants
from tumorkit.intake.variants import short_change
from tumorkit.model import new_file

CSQ = ("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from "
       "Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|HGVSp|CANONICAL\">")
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR"


def vcf(*records: str, header: str = CSQ) -> bytes:
    return "\n".join(["##fileformat=VCFv4.2", header, COLS, *records]).encode()


def rec(filt: str, csq: str) -> str:
    return f"3\t179234297\t.\tA\tG\t50\t{filt}\tDP=80;CSQ={csq}\tGT\t0/1"


def maf(*rows: str, sample: str = "SYNTHETIC-T1") -> bytes:
    head = "Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\tt_alt_count" \
           "\tt_depth"
    return "\n".join(["#version 2.4", head, *(f"{r}\t{sample}" if r.count("\t") == 2 else r
                                              for r in rows)]).encode()


def reasons(r) -> dict:
    return {x.what: x.reason for x in r.rejected}


def test_short_change_reads_hgvs_in_three_letter_and_short_form():
    assert short_change("ENSP00000263967.3:p.His1047Arg") == "p.H1047R"
    assert short_change("p.(Lys103AsnfsTer5)") == "p.K103Nfs*5"
    assert short_change("p.E545K") == "p.E545K" and short_change("p.Leu466Ter") == "p.L466*"
    assert short_change("p.Leu10=") is None and short_change("p.Leu10%3D") is None
    assert short_change("") is None and short_change("p.?") is None


def test_a_vep_vcf_keeps_pass_protein_altering_variants_and_says_why_not_the_rest():
    data = vcf(
        rec("PASS", "G|missense_variant|MODERATE|PIK3CA|ENSP1:p.His1047Leu|,"
                    "G|missense_variant|MODERATE|PIK3CA|ENSP2:p.His1047Arg|YES"),
        rec(".", "G|missense_variant|MODERATE|ESR1|ENSP3:p.Tyr537Ser|YES"),
        rec("PASS", "G|synonymous_variant|LOW|TP53|ENSP4:p.Leu10=|YES"),
        rec("PASS", "G|missense_variant|MODERATE|BRCA2|ENSP5:p.Asp2723His|YES"),
        rec("germline_risk", "G|missense_variant|MODERATE|AKT1|ENSP6:p.Glu17Lys|YES"),
        rec("PASS", "G|missense_variant|MODERATE|PIK3CA|ENSP2:p.His1047Arg|YES"),
        rec("PASS", "G|missense_variant|MODERATE|GATA3|.|YES"),
        "3\t1\t.\tA\tG")
    panel = {"PIK3CA", "ESR1", "TP53", "AKT1", "GATA3"}
    r = variants.read(data, filename="tumor.vcf", date="2026-02-01", panel=panel)
    e = r.entries[0]
    assert [(v["gene"], v["change"]) for v in e.details["variants"]] == [
        ("PIK3CA", "p.H1047R"), ("ESR1", "p.Y537S")]                  # the canonical transcript
    assert e.details["variants"][0]["vaf"] is None and e.details["variants"][0]["depth"] is None
    assert (e.kind, e.name, e.workbench, e.date) == ("sequencing", "TUMOR", "sequencing",
                                                      "2026-02-01")
    assert (e.details["assay"], e.details["panel"], e.details["sample"]) == (
        "VCF file", sorted(panel), "TUMOR")
    why = reasons(r)
    assert why["row 6"] == "TP53 synonymous_variant: not protein-altering"
    assert why["row 7"] == "BRCA2: not on the panel (AKT1, ESR1, GATA3, PIK3CA, TP53)"
    assert why["row 8"] == "FILTER is germline_risk: only PASS calls are kept"
    assert why["row 9"] == "PIK3CA p.H1047R repeats row 4"
    assert why["row 10"] == "GATA3: no protein change (HGVSp) in the annotation"
    assert why["row 11"] == "fewer than the 8 VCF columns"
    assert e.details["rejected"] == 6 and e.result == "PIK3CA p.H1047R, ESR1 p.Y537S"


def test_a_gzip_snpeff_vcf_and_the_files_the_route_refuses():
    ann = ("##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: 'Allele "
           "| Annotation | ...'\">")
    snpeff = ("G|frameshift_variant|HIGH|AKT1|ENSG1|transcript|ENST1|protein_coding|3/14|"
              "c.307del|p.Lys103AsnfsTer5|")
    data = gzip.compress(vcf(f"14\t1\t.\tA\tG\t50\tPASS\tANN={snpeff}", header=ann))
    r = variants.read(data, filename="t.vcf.gz")
    assert [v["change"] for v in r.entries[0].details["variants"]] == ["p.K103Nfs*5"]
    assert r.rejected == [] and r.entries[0].date is None
    for data, words in (
            (vcf(rec("PASS", "x"), header="##source=caller"), "no gene annotation"),
            (vcf(header=CSQ.replace("|HGVSp", "")), "lacks HGVSp"),
            (b"gene,change\nPIK3CA,H1047R\n", "neither a VCF"),
            (vcf(), "no variant records"),
            (b"\x1f\x8bnot gzip", "not a readable gzip")):
        r = variants.read(data, filename="x.vcf")
        assert r.entries == [] and r.rejected[0].what == "x.vcf" and words in r.rejected[0].reason


def test_a_maf_keeps_one_samples_variants_with_their_allele_fractions():
    data = maf("PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-T1\t30\t100",
               "MAP3K1\tFrame_Shift_Del\tp.K103Nfs*5",
               "TP53\tSilent\tp.L10=",
               "CDH1\tSplice_Site\t")
    r = variants.read(data, sample="biopsy 2")
    e = r.entries[0]
    assert [(v["gene"], v["change"], v["consequence"]) for v in e.details["variants"]] == [
        ("PIK3CA", "p.H1047R", "Missense_Mutation"), ("MAP3K1", "p.K103Nfs*5", "Frame_Shift_Del")]
    assert {k: e.details["variants"][0][k] for k in ("vaf", "alt", "depth")} == {
        "vaf": 0.3, "alt": 30, "depth": 100}
    assert e.details["variants"][1]["vaf"] is None
    assert (e.name, e.details["assay"], e.details["panel"]) == ("biopsy 2", "MAF file", None)
    assert [x.reason for x in r.rejected] == [
        "TP53 Silent: not protein-altering", "CDH1: no protein change (HGVSp) in the annotation"]
    bad = variants.read(maf("PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-T1\t-1\t100",
                            "ESR1\tMissense_Mutation\tp.Y537S\tSYNTHETIC-T1\t0\t0",
                            "TP53\tMissense_Mutation\tp.R175H\tSYNTHETIC-T1\t60\t50"))
    assert bad.entries[0].details["variants"] == [] and len(bad.rejected) == 3
    assert all("allele fraction" in x.reason for x in bad.rejected)
    two = variants.read(maf("PIK3CA\tMissense_Mutation\tp.H1047R\tS1\t1\t2",
                            "TP53\tMissense_Mutation\tp.R175H\tS2\t1\t2"))
    assert two.entries == [] and "2 tumor samples" in two.rejected[0].reason
    cols = variants.read(b"Hugo_Symbol\tHGVSp_Short\nTP53\tp.R175H\n")
    assert "missing column(s) Variant_Classification" in cols.rejected[0].reason


def test_any_gene_is_kept_without_a_panel_and_a_panel_filters():
    maf = variants.ADAPTER.example                 # holds ESR1 p.Y537S and PIK3CA p.H1047R
    every = variants.read(maf, date="2026-02-01").entries[0].details["variants"]
    assert {v["gene"] for v in every} == {"ESR1", "PIK3CA"}
    e = variants.read(maf, date="2026-02-01", panel={"ESR1"}).entries[0]
    assert [v["change"] for v in e.details["variants"]] == ["p.Y537S"]
    assert e.details["rejected"] == 1


def test_the_date_follows_the_files_dates_rule():
    rel = new_file("T-1", "r", "breast", dates="relative")
    assert variants.read(variants.ADAPTER.example, file=rel, day=30).entries[0].date == "2000-01-31"
    r = variants.read(variants.ADAPTER.example, filename="s.maf", month=2)
    assert r.entries == [] and "anchor" in r.rejected[0].reason
    assert variants.ADAPTER.accepts("s.maf", b"")
    assert variants.ADAPTER.accepts("x", b"##fileformat=VCFv4.2")
    assert not variants.ADAPTER.accepts("labs.csv", b"date,analyte")
