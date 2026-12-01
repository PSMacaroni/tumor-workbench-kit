import gzip
import time
from pathlib import Path

from tumorkit import dna
from tumorkit.intake import MAX_BYTES, copy_number
from tumorkit.model import add_version, new_file

EXAMPLES = Path(__file__).resolve().parents[1] / "tumorkit" / "examples" / "breast"


def tsv(*rows: str) -> bytes:
    return "\n".join(rows).encode()


def reasons(r) -> dict:
    return {x.what: x.reason for x in r.rejected}


def test_a_seg_file_becomes_one_copy_number_entry_of_log2_segments():
    r = copy_number.read((EXAMPLES / "copy_number_1.seg").read_bytes(), filename="t.seg",
                         date="2026-05-02", purity=0.6, ploidy=2.1, estimates_source="ASCAT")
    e = r.entries[0]
    assert r.rejected == [] and e.kind == "sequencing" and e.workbench == "sequencing"
    assert e.name == "SYN-BREAST-001-T3" and e.date == "2026-05-02"
    assert e.details["variants"] == [] and "copy_number" not in e.details
    assert e.details["segments"][5] == {"chrom": "11", "start": 69_000_001, "end": 70_500_000,
                                        "log2": 1.35}
    assert (e.details["purity"], e.details["ploidy"], e.details["estimates_source"]) == (
        0.6, 2.1, "ASCAT")
    f = add_version(new_file("P-1", "x", "breast"), r.entries, "v")  # the model accepts it
    assert dna.is_copy_number(f.active[0])


def test_gdc_segments_ascat_copies_and_bad_rows():
    data = tsv("GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number",
               "A1\tchr1\t1\t1000\t2\t1", "A1\tchrX\t5\t5\t0\t0", "A1\tchr2\t10\t5\t3\t2",
               "A1\tchr3\t1\tx\t3\t2", "A1\tchr4\t1\t9\t-1\t0", "A1\tchr5\t1\t9\tNA\t0",
               "A1\tchrM\t1\t9\t6,500\t0")
    r = copy_number.read(data)
    segs = r.entries[0].details["segments"]
    assert segs == [{"chrom": "1", "start": 1, "end": 1000, "copies": 2.0},
                    {"chrom": "X", "start": 5, "end": 5, "copies": 0.0}]  # one base: allowed
    why = reasons(r)
    assert "after end" in why["line 4"] and "not positions" in why["line 5"]
    assert "0 or more" in why["line 6"] and "not a copy number" in why["line 8"]
    assert why["1 rows (first at line 7)"] == "no value given"
    assert r.entries[0].details["assay"] == "GDC ASCAT segments (copies)"
    gdc = copy_number.read(tsv("GDC_Aliquot\tChromosome\tStart\tEnd\tNum_Probes\tSegment_Mean",
                               "A1\t1\t1\t100\t5\t-0.31"))
    assert gdc.entries[0].details["segments"][0]["log2"] == -0.31
    two = copy_number.read(tsv("ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean",
                               "S1\t1\t1\t9\t1\t0.1", "S2\t1\t1\t9\t1\t0.1"), filename="x.seg")
    assert two.entries == [] and "one sample at a time" in two.rejected[0].reason


def test_gene_level_tables_gdc_and_cbioportal():
    gdc = tsv("gene_id\tgene_name\tchromosome\tstart\tend\tcopy_number\tmin_copy_number",
              "ENSG1\tERBB2\tchr17\t39687914\t39730426\t8\t8",
              "ENSG2\tCDKN2A\tchr9\t21967752\t21995301\t0\t0",
              "ENSG3\tERBB2\tchr17\t1\t2\t3\t3", "ENSG4\tPTEN\tchr10\t87863113\t87971930\t\t")
    r = copy_number.read(gdc, sample="T1", ploidy=2)
    rows = r.entries[0].details["copy_number"]
    assert rows[0] == {"gene": "ERBB2", "copies": 8.0, "chrom": "17", "start": 39_687_914}
    assert [g["gene"] for g in rows] == ["ERBB2", "CDKN2A"]
    assert reasons(r)["line 4"] == "ERBB2 repeats line 2"
    assert r.entries[0].name == "T1" and r.entries[0].result == "2 genes"
    wide = copy_number.read(tsv("Hugo_Symbol\tEntrez_Gene_Id\tTCGA-XX-0001-01",
                                "ERBB2\t2064\t2", "CDKN2A\t1029\t-2", "MYC\t4609\t3",
                                "TP53\t7157\t-1.0", "AKT1\t207\t0.5"))
    e = wide.entries[0]
    assert e.name == "TCGA-XX-0001-01" and e.details["assay"] == "cBioPortal discrete copy number"
    assert e.details["copy_number"] == [{"gene": "ERBB2", "call": 2}, {"gene": "CDKN2A",
                                        "call": -2}, {"gene": "TP53", "call": -1}]
    assert all("from -2 to 2" in x.reason for x in wide.rejected)
    long = copy_number.read(tsv("Hugo_Symbol\tSample_Id\tValue", "ERBB2\tS9\t2"))
    assert long.entries[0].details["copy_number"] == [{"gene": "ERBB2", "call": 2}]
    many = copy_number.read(tsv("Hugo_Symbol\tS1\tS2", "ERBB2\t2\t0"))
    assert "2 sample columns" in many.rejected[0].reason


def test_the_options_and_their_refusals():
    seg = (EXAMPLES / "copy_number_1.seg").read_bytes()
    for opts, words in (({"purity": 60}, "0.6 for 60%"), ({"ploidy": 11}, "at most 10"),
                        ({"purity": 0}, "above 0"), ({"sample_type": "urine"}, "not one of"),
                        ({"sample_type": "plasma", "purity": 0.3}, "tumor fraction"),
                        ({"date": "2026-13-01"}, "not a date")):
        r = copy_number.read(seg, filename="t.seg", **opts)
        assert r.entries == [] and words in r.rejected[0].reason, opts
    rel = new_file("T-1", "r", "breast", dates="relative")
    assert copy_number.read(seg, file=rel, day=30).entries[0].date == "2000-01-31"
    names = [o.name for o in copy_number.ADAPTER.options]
    assert names[0] == "date" and "file" not in names and "filename" not in names


def test_empty_wrong_kind_oversized_and_gzip():
    seg = (EXAMPLES / "copy_number_1.seg").read_bytes()
    assert copy_number.read(gzip.compress(seg)).entries[0].details["segments"]
    for data, words in ((b"", "empty"), (b"ID\tchrom\tloc.start\tloc.end\tseg.mean\n",
                                          "no row"),
                        (b"date,analyte,value\n2026-01-01,CEA,5\n", "not a copy-number file"),
                        (b"#" * (MAX_BYTES + 1), "too large"), (b"\x1f\x8bbad", "gzip")):
        r = copy_number.read(data, filename="x.seg")
        assert r.entries == [] and words in r.rejected[0].reason, words
    assert copy_number.ADAPTER.accepts("t.seg", b"")
    assert copy_number.ADAPTER.accepts("x.txt", b"Hugo_Symbol\tEntrez_Gene_Id\tS1\n")
    assert not copy_number.ADAPTER.accepts("x.maf", b"Hugo_Symbol\tVariant_Classification\n")
    assert not copy_number.ADAPTER.accepts("labs.csv", b"date,analyte")


def test_the_row_caps_and_a_long_line_stay_fast():
    head = "ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean"
    rows = [f"S\t1\t{i}\t{i}\t1\t0.1" for i in range(1, copy_number.MAX_SEGMENTS + 2)]
    over = copy_number.read(tsv(head, *rows))
    assert over.entries == [] and "more than 50,000" in over.rejected[0].reason
    start = time.monotonic()
    r = copy_number.read(tsv(head, "S\t1\t1\t9\t1\t" + "9" * 200_000))
    assert time.monotonic() - start < 2 and r.entries == []
    assert len(r.rejected[0].reason) < 200


def test_r_quoted_headers_and_cells_are_read():
    data = tsv('"ID"\t"chrom"\t"loc.start"\t"loc.end"\t"num.mark"\t"seg.mean"',
               '"S1"\t"chr1"\t1\t100\t5\t0.25')
    e = copy_number.read(data).entries[0]
    assert e.details["segments"] == [{"chrom": "1", "start": 1, "end": 100, "log2": 0.25}]
    assert copy_number.ADAPTER.accepts("x.txt", b'"Hugo_Symbol"\t"S1"\n')


def test_the_genes_option_keeps_genes_before_the_cap_and_records_the_panel():
    head = "gene_id\tgene_name\tchromosome\tstart\tend\tcopy_number"
    rows = [f"ENSG{i}\tG{i}\tchr1\t{i + 1}\t{i + 2}\t2" for i in range(copy_number.MAX_GENES + 1)]
    data = tsv(head, *rows, "ENSGx\tERBB2\tchr17\t5\t9\t8")
    over = copy_number.read(data)
    assert over.entries == [] and "genes option" in over.rejected[0].reason
    e = copy_number.read(data, genes=["ERBB2", "G3", "NOT_THERE"]).entries[0]
    assert [g["gene"] for g in e.details["copy_number"]] == ["G3", "ERBB2"]
    assert e.details["panel"] == ["ERBB2", "G3"]
    seg = copy_number.read((EXAMPLES / "copy_number_1.seg").read_bytes(), genes=["ERBB2"])
    assert "panel" not in seg.entries[0].details and any("gene-level" in n for n in seg.notes)


def test_a_dot_is_always_a_decimal_point():
    seg = copy_number.read(tsv("ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean",
                               "S1\t1\t1\t9\t5\t1.234", "S1\t2\t1\t9\t5\t-1.250",
                               "S1\t3\t1\t9\t5\t8.000", "S1\t4\t1\t9\t5\t6,500"))
    assert [s["log2"] for s in seg.entries[0].details["segments"]] == [1.234, -1.25, 8.0]
    assert "not a log2 ratio" in seg.rejected[0].reason  # a comma that may be thousands
    genes = copy_number.read(tsv("gene_id\tgene_name\tchromosome\tstart\tend\tcopy_number",
                                 "E1\tERBB2\tchr17\t5\t9\t8.000", "E2\tMYC\tchr8\t5\t9\t1.234"))
    assert [g["copies"] for g in genes.entries[0].details["copy_number"]] == [8.0, 1.234]


def test_the_genes_option_matches_any_case_and_names_itself_when_nothing_matches():
    data = tsv("Hugo_Symbol\tS1", "ERBB2\t2", "MYC\t1")
    e = copy_number.read(data, genes=["erbb2"]).entries[0]
    assert e.details["copy_number"] == [{"gene": "ERBB2", "call": 2}]  # the file's spelling
    assert e.details["panel"] == ["ERBB2"]
    none = copy_number.read(data, genes=["ERBB3", "TP53"], filename="x.txt")
    assert none.entries == [] and "none of the 2 genes given" in none.rejected[0].reason


def test_a_name_from_the_file_is_noted_and_a_gzip_past_the_limit_is_refused():
    seg = (EXAMPLES / "copy_number_1.seg").read_bytes()
    assert any("came from the file" in n for n in copy_number.read(seg).notes)
    assert not copy_number.read(seg, sample="biopsy 3").notes
    bomb = gzip.compress(b"ID\tchrom\tloc.start\tloc.end\tseg.mean\n" + b" " * (MAX_BYTES + 1))
    r = copy_number.read(bomb, filename="b.seg.gz")
    assert r.entries == [] and "once unzipped" in r.rejected[0].reason


def test_a_one_base_segment_goes_through_add_version():
    r = copy_number.read(tsv("ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean",
                             "S1\t7\t55019017\t55019017\t1\t1.2"))
    f = add_version(new_file("P-1", "x", "breast"), r.entries, "v")
    assert f.active[0].details["segments"][0]["start"] == f.active[0].details["segments"][0]["end"]
