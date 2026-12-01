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


# ------------------------------------------------------------------ wave 2: read counts and keys

PIK = "G|missense_variant|MODERATE|PIK3CA|ENSP2:p.His1047Arg|YES"
ESR = "G|missense_variant|MODERATE|ESR1|ENSP3:p.Tyr537Ser|YES"
TP5 = "G|missense_variant|MODERATE|TP53|ENSP4:p.Arg175His|YES"


def two_col(*records, header=CSQ, extra=()):
    cols = COLS.replace("\tTUMOR", "\tNORMAL\tTUMOR")
    return "\n".join(["##fileformat=VCFv4.2", *extra, header, cols, *records]).encode()


def fmt(csq, fmt_keys, normal, tumor, alts="G", filt="PASS"):
    return f"3\t1\t.\tA\t{alts}\t50\t{filt}\tCSQ={csq}\t{fmt_keys}\t{normal}\t{tumor}"


def test_a_vcf_reads_ad_and_dp_of_the_named_tumor_column():
    data = two_col(fmt(PIK, "GT:AD:DP", "0/0:50,0:50", "0/1:70,30:100"),
                   fmt(ESR, "GT:AF", "0/0:0", "0/1:0.12"),
                   fmt(TP5, "GT:AD", "0/0:40,0", "0/1:30,10", alts="G,T"),
                   fmt(TP5.replace("TP53", "AKT1"), "GT:AD:DP", ".", "0/1:10,20:15"),
                   fmt(TP5.replace("TP53", "GATA3"), "GT:AF", ".", "0/1:12"),
                   fmt(TP5.replace("TP53", "CDH1"), "GT:AD", ".", "0/1:x,3"),
                   fmt(PIK.replace("PIK3CA", "KRAS"), "GT", ".", "0/1", filt="lowqual"),
                   extra=("##reference=file:///refs/GRCh38.fa",))
    r = variants.read(data, tumor_sample="TUMOR")
    e = r.entries[0]
    by = {v["gene"]: v for v in e.details["variants"]}
    assert (by["PIK3CA"]["alt"], by["PIK3CA"]["depth"], by["PIK3CA"]["vaf"]) == (30, 100, 0.3)
    assert (by["ESR1"]["alt"], by["ESR1"]["vaf"]) == (None, 0.12)       # AF: a fraction
    assert by["TP53"]["vaf"] is None and any("multi-allelic" in n for n in r.notes)
    why = {x.what: x.reason for x in r.rejected}
    assert "read counts 20 of 15" in why["row 8"]
    assert "outside 0 to 1" in why["row 9"] and "percent" in why["row 9"]
    assert "not two read counts" in why["row 10"] and "FILTER" in why["row 11"]
    assert e.name == "TUMOR" and e.details["genome_build"] == "GRCh38"
    # every passed record with a protein-altering consequence, refused rows included: the
    # burden counts calls, not the variants this route keeps
    assert e.details["counts"] == {"records": 7, "passed": 6, "protein_altering": 6,
                                   "filtered": True}
    assert any("came from the file" in n for n in r.notes)
    named = variants.read(two_col(fmt(PIK, "GT:AD", "0/0:9,0", "0/1:9,1"),
                                  extra=("##tumor_sample=TUMOR",)))
    assert named.entries[0].details["variants"][0]["alt"] == 1
    unnamed = variants.read(two_col(fmt(PIK, "GT:AD", "0/0:9,0", "0/1:9,1")), filename="t.vcf")
    assert unnamed.entries == [] and "option tumor_sample" in unnamed.rejected[0].reason
    wrong = variants.read(two_col(fmt(PIK, "GT", ".", ".")), tumor_sample="BLOOD")
    assert "not a column" in wrong.rejected[0].reason


def test_strelka_tier_counts_are_not_read_and_said_so():
    data = vcf(f"3\t1\t.\tA\tG\t50\tPASS\tCSQ={PIK}\tDP:AU:CU:GU:TU\t90:0,0:0,0:30,31:0,0")
    r = variants.read(data)
    assert r.entries[0].details["variants"][0]["vaf"] is None
    assert any("Strelka" in n for n in r.notes)


def test_a_maf_reads_ref_plus_alt_when_it_has_no_depth_and_its_build():
    head = ("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\t"
            "t_alt_count\tt_ref_count\tNCBI_Build")
    data = "\n".join([head, "PIK3CA\tMissense_Mutation\tp.H1047R\tS1\t25\t75\tGRCh37",
                      "ESR1\tMissense_Mutation\tp.Y537S\tS1\t5\t\tGRCh37"]).encode()
    e = variants.read(data).entries[0]
    assert [(v["alt"], v["depth"], v["vaf"]) for v in e.details["variants"]] == [
        (25, 100, 0.25), (None, None, None)]
    assert e.details["genome_build"] == "GRCh37"
    assert e.details["counts"] == {"records": 2, "passed": 2, "protein_altering": 2,
                                   "filtered": False}


def test_the_options_fill_the_new_keys_and_plasma_opens_the_ctdna_workbench():
    maf = variants.ADAPTER.example
    e = variants.read(maf, sample_type="plasma", site="blood", territory_mb=1.2).entries[0]
    assert e.workbench == "ctdna" and e.details["sample_type"] == "plasma"
    assert (e.details["site"], e.details["territory_mb"]) == ("blood", 1.2)
    t = variants.read(maf, sample_type="tissue").entries[0]
    assert t.workbench == "sequencing" and "site" not in t.details
    assert "sample_type" not in variants.read(maf).entries[0].details  # not stated
    for bad, words in (({"sample_type": "urine"}, "not one of"),
                       ({"territory_mb": 0}, "above 0"), ({"territory_mb": "nan"}, "above 0")):
        r = variants.read(maf, filename="x.maf", **bad)
        assert r.entries == [] and words in r.rejected[0].reason
    names = [o.name for o in variants.ADAPTER.options]
    assert names == ["sample_type", "site", "territory_mb", "tumor_sample"]


def test_an_empty_panel_is_not_stated_and_keeps_every_gene():
    from tumorkit.model import add_version
    e = variants.read(variants.ADAPTER.example, panel=set()).entries[0]
    assert e.details["panel"] is None and len(e.details["variants"]) == 2
    add_version(new_file("T-1", "x", "breast"), [e], "v")  # the model accepts it


def test_builds_read_names_before_numbers_and_keep_another_assemblys_name():
    assert variants.build_name("/refs/v1.38/hg19.fa") == "GRCh37"
    assert variants.build_name("file:///x/GRCh38.fa") == "GRCh38"
    assert variants.build_name("37") == "GRCh37" and variants.build_name("") == ""
    assert variants.build_name("file:///refs/T2T-CHM13v2.fa") == ""
    assert "T2T-CHM13v2" in variants.build_note("file:///refs/T2T-CHM13v2.fa")
    assert variants.build_name("Homo_sapiens_assembly38.fasta") == "GRCh38"
    assert variants.build_name("human_g1k_v37.fasta") == "GRCh37"
    for blank in (".", "NA", ""):
        assert variants.build_name(blank) == "" and variants.build_note(blank) == ""
    assert len(variants.build_note("x" * 300)) < 120  # quotes at most 40 characters
    assert variants.build_name("hg19_to_GRCh38.fa") == ""
    assert "names both GRCh37 and GRCh38" in variants.build_note("hg19_to_GRCh38.fa")
    # "v37" alone names no build: GENCODE v37 is a GRCh38 release; 1000 Genomes' g1k_v37 is b37
    assert variants.build_name("gencode.v37.annotation") == ""
    assert "is not GRCh37 or GRCh38" in variants.build_note("gencode.v37.annotation")
    assert variants.build_name("GRCh38/gencode.v37.fa") == "GRCh38"
    assert variants.build_name("/refs/human_g1k_v37_decoy.fasta") == "GRCh37"
    assert variants.build_name("/ref/ab37c.fa") == ""  # whole tokens only
    assert variants.build_name("/ref/hs37d5.fa") == "GRCh37"
    assert variants.build_name("GRCh38.p13") == "GRCh38"


def test_a_cna_table_is_not_offered_to_the_variants_route_and_counts_are_ascii():
    assert not variants.ADAPTER.accepts("data_CNA.txt", b"Hugo_Symbol\tEntrez_Gene_Id\tS1\n")
    assert variants.ADAPTER.accepts("x.txt", b"Hugo_Symbol\tVariant_Classification\n")
    two = "²"  # a superscript two: isdigit says yes, int() refuses it
    r = variants.read(maf(f"PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-T1\t{two}\t100"))
    assert "read counts ² of 100" in r.rejected[0].reason  # as written, no sentinel
    r = variants.read(maf("PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-T1\t30.0\t100.0"))
    v = r.entries[0].details["variants"][0]
    assert (v["alt"], v["depth"], r.rejected) == (30, 100, [])  # a spreadsheet's ".0"
    r = variants.read(maf("PIK3CA\tMissense_Mutation\tp.H1047R\tSYNTHETIC-T1\t30.5\t100"))
    assert "read counts 30.5 of 100" in r.rejected[0].reason
    long = "G" * 300
    r = variants.read(vcf(rec("PASS", f"G|missense_variant|MODERATE|{long}|ENSP:p.H1R|YES")),
                      panel={"TP53"})
    assert len(r.rejected[0].reason) < 120  # outside text quoted at most 40 characters


def test_a_mafs_filter_column_is_read_by_the_vcf_rule():
    head = ("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\t"
            "t_alt_count\tt_depth\tFILTER\tNCBI_Build")
    data = "\n".join([head, "PIK3CA\tMissense_Mutation\tp.H1047R\tS1\t30\t100\tPASS\t38",
                      "ESR1\tMissense_Mutation\tp.Y537S\tS1\t5\t100\tcommon_variant\t38",
                      "TP53\tMissense_Mutation\tp.R175H\tS1\t5\t100\t\t38"]).encode()
    r = variants.read(data)
    e = r.entries[0]
    assert [v["gene"] for v in e.details["variants"]] == ["PIK3CA"]
    assert [x.reason for x in r.rejected] == [
        "FILTER is common_variant: only PASS calls are kept",
        "FILTER is empty: only PASS calls are kept"]
    assert e.details["counts"] == {"records": 3, "passed": 1, "protein_altering": 1,
                                   "filtered": True}
    assert e.details["genome_build"] == "GRCh38"
    plain = variants.read(variants.ADAPTER.example)
    assert plain.entries[0].details["counts"]["filtered"] is False
    assert any("no FILTER column" in n for n in plain.notes)


def test_a_vcf_af_is_read_with_its_dot_as_a_decimal_point():
    for af, vaf in (("0.125", 0.125), (".5", 0.5), ("1.000", 1.0)):
        r = variants.read(vcf(f"3\t1\t.\tA\tG\t50\tPASS\tCSQ={PIK}\tGT:AF\t0/1:{af}"))
        assert r.entries[0].details["variants"][0]["vaf"] == vaf, af
    for af in ("1.234", "1_0", "nan", "0,5"):
        r = variants.read(vcf(f"3\t1\t.\tA\tG\t50\tPASS\tCSQ={PIK}\tGT:AF\t0/1:{af}"))
        assert r.entries[0].details["variants"] == [], af


def test_the_size_limit_and_a_large_file_stay_fast():
    from tumorkit.intake import MAX_BYTES
    big = variants.read(b"#" * (MAX_BYTES + 1), filename="big.maf")
    assert big.entries == [] and "too large" in big.rejected[0].reason
    long = "x" * 200_000
    r = variants.read(vcf(f"3\t1\t.\tA\tG\t50\tPASS\tCSQ={PIK}\tGT:AF\t0/1:{long}"))
    assert "is not a number" in r.rejected[0].reason and len(r.rejected[0].reason) < 120
    r = variants.read(vcf(f"3\t1\t.\tA\tG\t50\tPASS\tCSQ={PIK}\tGT:AD\t0/1:{long},1"))
    assert "not two read counts" in r.rejected[0].reason
