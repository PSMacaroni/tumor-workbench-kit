"""The omics_table route: GDC STAR counts, GDC RPPA and two-column tables, on synthetic bytes."""

import time

from tumorkit.intake import MAX_BYTES, ingest, omics_table
from tumorkit.model import OMICS_MAX_FEATURES, add_version, new_file
from tumorkit.store import Store

STAR_HEAD = (b"# gene-model: GENCODE v36\n"
             b"gene_id\tgene_name\tgene_type\tunstranded\tstranded_first\tstranded_second\t"
             b"tpm_unstranded\tfpkm_unstranded\tfpkm_uq_unstranded\n")
STAR = (STAR_HEAD
        + b"N_unmapped\t\t\t10\t10\t10\t\t\t\n"
        + b"N_multimapping\t\t\t5\t5\t5\t\t\t\n"
        + b"SYN-1\tESR1\tprotein_coding\t100\t50\t50\t48.2\t20.1\t25.3\n"
        + b"SYN-2\tPGR\tprotein_coding\t10\t5\t5\t1.234\t0.5\t0.6\n"
        + b"SYN-3\t\tlncRNA\t1\t1\t1\t0.1\t0.1\t0.1\n"          # no symbol
        + b"SYN-4\tESR1\tprotein_coding\t1\t1\t1\t9\t1\t1\n"     # a second ESR1: a note
        + b"SYN-7_PAR_Y\tPGR\tprotein_coding\t0\t0\t0\t0\t0\t0\n"  # a Y copy: skipped
        + b"SYN-5\tERBB2\tprotein_coding\t1\t1\t1\t-3\t1\t1\n"   # TPM below 0
        + b"SYN-6\tGZMA\tprotein_coding\t1\t1\t1\tinf\t1\t1\n")  # not finite
RPPA = (b"AGID\tlab_id\tcatalog_number\tset_id\tpeptide_target\tprotein_expression\n"
        b"AGID00001\t1\tc1\ts1\tER-alpha\t1.25\n"
        b"AGID00002\t2\tc2\ts1\tAKT_pS473\t-0.40\n"
        b"AGID00003\t3\tc3\ts1\tHER2\tNA\n")


def test_star_counts_keep_tpm_by_symbol_and_refuse_bad_rows_by_line():
    r = omics_table.read(STAR, filename="sample.rna_seq.augmented_star_gene_counts.tsv")
    (e,) = r.entries
    d = e.details
    assert (e.kind, d["layer"], d["scale"], e.workbench) == ("omics", "rna", "tpm", "omics")
    assert d["values"] == {"ESR1": 48.2, "PGR": 1.234}  # 1.234 is a decimal, not a thousand
    assert d["reference"] is None and d["rejected"] == 3
    assert [x.what for x in r.rejected] == ["line 6", "line 9", "line 10"]
    reasons = " | ".join(x.reason for x in r.rejected)
    for said in ("no gene symbol", "below 0", "finite"):
        assert said in reasons, said
    assert any("1 rows repeat a gene name" in n for n in r.notes)  # one note, not a refusal
    assert any("no reference cohort" in n for n in r.notes)
    assert e.source == "omics_table: sample.rna_seq.augmented_star_gene_counts.tsv"


def test_rppa_keeps_the_arrays_antibody_names_on_log2():
    r = omics_table.read(RPPA, filename="rppa.tsv", layer="rna", scale="tpm")
    d = r.entries[0].details
    assert (d["layer"], d["scale"], d["assay"]) == ("protein", "log2", "GDC RPPA")
    assert d["values"] == {"ER-alpha": 1.25, "AKT_pS473": -0.4}
    assert r.rejected[0].reason == "no value"
    assert any("options were not used" in n for n in r.notes)


def test_a_two_column_table_needs_its_layer_and_scale():
    data = b"gene,value\nESR1,1.5\nPGR,-0.5\n"
    no = omics_table.read(data, filename="z.csv")
    assert not no.entries and "layer" in no.rejected[0].reason
    r = omics_table.read(data, filename="z.csv", layer="rna", scale="z-score",
                         reference="TCGA-BRCA primary tumors", sample="S1", date="2026-03-01")
    (e,) = r.entries
    assert e.details["reference"] == {"name": "TCGA-BRCA primary tumors", "n": None}
    assert (e.details["sample"], e.date) == ("S1", "2026-03-01")
    assert any("z-scores relative to the cohort" in n for n in r.notes)
    assert omics_table.read(data, filename="z.csv", layer="dna", scale="tpm").rejected
    tpm = omics_table.read(data.replace(b"-0.5", b"0.5"), filename="t.csv", layer="rna",
                           scale="tpm", reference="Some cohort")
    assert tpm.entries[0].details["reference"] == {"name": "Some cohort", "n": None}
    assert any("used for no cutoff" in n for n in tpm.notes)


def test_two_rows_that_differ_only_by_case_keep_the_first_spelling():
    r = omics_table.read(b"gene,value\nesr1,1\nESR1,2\n", filename="c.csv", layer="rna",
                         scale="log2")
    assert r.entries[0].details["values"] == {"esr1": 1.0}
    assert "differs only by case" in r.rejected[0].reason


def test_a_long_first_cell_is_refused_fast():
    for cell in (b"cg" + b"1" * 130_000, b"1" * 130_000):
        t = time.perf_counter()
        r = omics_table.read(b"gene\tbeta\n" + cell + b"\t0.5\n", filename="long.tsv")
        assert time.perf_counter() - t < 2
        assert not r.entries and r.rejected


def test_a_genes_list_that_matches_nothing_is_refused_and_names_a_non_symbol():
    r = omics_table.read(STAR, filename="s", genes=[5, None])
    assert not r.entries
    assert "none of the 2 genes given is in the table; '5' is not a gene symbol" in \
        r.rejected[0].reason
    absent = omics_table.read(STAR, filename="s", genes=["KRAS", "TP53"])
    assert "none of the 2 genes given is in the table" in absent.rejected[0].reason
    one = omics_table.read(STAR, filename="s", genes=["KRAS"])
    assert one.rejected[0].reason == "the 1 gene given is not in the table"
    some = omics_table.read(STAR, filename="s", genes=["ESR1", 7])
    assert some.entries[0].details["values"] == {"ESR1": 48.2}
    assert any("'7' is not a gene symbol" in n for n in some.notes)


def test_a_genes_option_that_is_not_a_list_is_refused():
    for genes in (5, "ESR1"):
        r = omics_table.read(STAR, filename="s", genes=genes)
        assert not r.entries and "list of gene symbols" in r.rejected[0].reason


def test_methylation_betas_and_their_bounds():
    r = omics_table.read(b"gene\tbeta\nESR1\t0.62\nBRCA1\t1.2\nGSTP1\t0.05\n", filename="m.tsv")
    d = r.entries[0].details
    assert (d["layer"], d["scale"]) == ("methylation", "beta")
    assert d["values"] == {"ESR1": 0.62, "GSTP1": 0.05}
    assert "outside 0 to 1" in r.rejected[0].reason


def test_ensembl_ids_and_probes_are_refused_with_the_reason():
    r = omics_table.read(b"gene,value\nENSG00000091831.24,3\nESR1,4\n", filename="x.csv",
                         layer="rna", scale="tpm")
    assert r.entries[0].details["values"] == {"ESR1": 4.0}
    assert "Ensembl id" in r.rejected[0].reason
    probe = omics_table.read(b"Composite Element REF\tBeta_value\ncg00000029\t0.5\n",
                             filename="p.txt")
    assert not probe.entries and "aggregate" in probe.rejected[0].reason
    probe2 = omics_table.read(b"gene\tbeta\ncg00000029\t0.5\ncg00000108\t0.4\n",
                              filename="p.tsv")
    assert not probe2.entries and "aggregate" in probe2.rejected[0].reason


def test_the_genes_option_keeps_only_those():
    r = omics_table.read(STAR, filename="s.tsv", genes=["esr1"])
    assert r.entries[0].details["values"] == {"ESR1": 48.2}
    assert any("1 features kept of" in n for n in r.notes)


def test_a_semicolon_file_reads_a_decimal_comma_and_refuses_an_ambiguous_one():
    r = omics_table.read(b"gene;value\nESR1;1,5\nPGR;6.500\n", filename="x.csv",
                         layer="rna", scale="log2")
    assert r.entries[0].details["values"] == {"ESR1": 1.5}
    assert "thousands" in r.rejected[0].reason


def test_wrong_empty_header_only_and_oversized_files_are_refused_not_raised():
    too_long = b'gene,value\nESR1,"' + b"7" * 200_000 + b'"\n'  # csv.Error
    for data in (b"", b"\x89PNG\r\n\x1a\n", b"a" * (MAX_BYTES + 1), too_long,
                 b"date,analyte,value,unit\n2026-01-05,CEA,3,ng/mL\n", STAR_HEAD,
                 "not bytes"):
        r = omics_table.read(data, filename="x")
        assert r.entries == [] and r.rejected


def test_a_relative_file_takes_a_day_and_refuses_a_calendar_date():
    rel = new_file("P-0002", "Example", "breast", dates="relative")
    assert omics_table.read(STAR, filename="s", file=rel, day=30).entries[0].date == "2000-01-31"
    calendar = omics_table.read(STAR, file=rel, date="2026-01-01")
    assert "day or a month" in calendar.rejected[0].reason


def test_60000_features_are_read_in_reasonable_time_and_more_are_refused():
    def table(n):
        return b"gene\tvalue\n" + b"".join(b"G%d\t%d.5\n" % (i, i % 97) for i in range(n))
    t = time.perf_counter()
    r = omics_table.read(table(OMICS_MAX_FEATURES), filename="big.tsv", layer="rna", scale="tpm")
    file = add_version(new_file("P-0003", "Example", "breast"), r.entries, "omics")
    assert time.perf_counter() - t < 10
    assert len(file.entries[0].details["values"]) == OMICS_MAX_FEATURES
    over = omics_table.read(table(OMICS_MAX_FEATURES + 1), filename="big.tsv", layer="rna",
                            scale="tpm")
    assert not over.entries and "at most 60,000" in over.rejected[0].reason


def test_detect_and_importing_twice_adds_nothing(tmp_path):
    assert omics_table.ADAPTER.accepts("x.tsv", STAR[:4096])
    assert omics_table.ADAPTER.accepts("x.tsv", RPPA)
    assert omics_table.ADAPTER.accepts("z.csv", b"gene,value\nESR1,1\n")
    assert not omics_table.ADAPTER.accepts("l.csv", b"date,analyte,value,unit\n")
    assert omics_table.read(omics_table.ADAPTER.example).entries  # the example needs no options
    file = Store(tmp_path).new("Example", "breast")
    once, _ = ingest(file, omics_table.read(STAR, filename="s"), "rna")
    twice, already = ingest(once, omics_table.read(STAR, filename="s"), "rna again")
    assert twice == once and len(already) == 1
