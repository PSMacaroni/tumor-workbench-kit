"""The ctDNA CSV route, on hand-written synthetic rows."""

import time
from pathlib import Path

import pytest

from tumorkit.intake import MAX_BYTES, ingest
from tumorkit.intake import ctdna_csv as route
from tumorkit.model import add_version, new_file

HEAD = b"date,gene,change,vaf\n"


def rows(*lines, head=HEAD):
    return head + b"".join(line.encode() + b"\n" for line in lines)


def reasons(result):
    return {r.what: r.reason for r in result.rejected}


def test_the_example_reads_as_one_plasma_sample_per_date_and_loads():
    r = route.read(route.EXAMPLE, filename="ctdna.csv")
    assert not r.rejected and len(r.entries) == 4
    first = r.entries[0]
    d = first.details
    assert first.kind == "sequencing" and first.workbench == "ctdna" and first.date == "2025-06-10"
    assert d["sample_type"] == "plasma" and d["panel"] is None
    assert d["detection_limit"] == 0.001 and d["tumor_fraction"] == 0.01
    assert d["assay"] == "Synthetic plasma panel" and d["rejected"] == 0
    assert [t["gene"] for t in d["tracked"]] == ["PIK3CA", "GATA3", "ESR1", "DNMT3A"]
    assert [(v["gene"], v["vaf"], v["alt"], v["depth"]) for v in d["variants"]] == [
        ("PIK3CA", 0.004, 20, 5000), ("DNMT3A", 0.011, 55, 5000)]
    assert first.result == "2 of 4 tracked variants detected"
    f = add_version(new_file("P-1", "Synthetic", "breast", kind="synthetic"), r.entries, "ctDNA")
    assert len(f.active) == 4  # the contract's checks pass
    shipped = Path(__file__).parent.parent / "tumorkit/examples/breast/ctdna_1.csv"
    assert shipped.read_bytes().replace(b"\r\n", b"\n") == route.EXAMPLE


@pytest.mark.parametrize("written,stored", [
    ("H1047R", "p.H1047R"), ("p.His1047Arg", "p.H1047R"), ("p.H1047R", "p.H1047R"),
    ("p.Glu746_Ala750del", "p.E746_A750del"), ("p.(Lys103AsnfsTer5)", "p.K103Nfs*5"),
    ("c.1234+1G>A", "c.1234+1G>A")])
def test_changes_are_brought_to_the_contracts_form(written, stored):
    r = route.read(rows(f"2026-01-05,PIK3CA,{written},0.01"))
    assert not r.rejected and r.entries[0].details["tracked"][0]["change"] == stored
    assert r.entries[0].details["variants"][0]["change"] == stored


@pytest.mark.parametrize("written", ["His1047", "p.Hiss1047Arg", "p.=", "p.?", "exon 19 del",
                                     "c.12XY", ""])
def test_a_change_that_has_no_contract_form_is_refused(written):
    r = route.read(rows(f"2026-01-05,PIK3CA,{written},0.01"))
    assert not r.entries and "is not a protein change" in reasons(r)["row 2"]


def test_percent_columns_are_divided_and_said_so_fractions_above_one_refused():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,1.5", "2026-01-05,ESR1,D538G,0.8%",
                        head=b"date,gene,change,vaf_percent,detection limit (%),tumor fraction\n"))
    assert not r.rejected
    v = r.entries[0].details["variants"]
    assert [x["vaf"] for x in v] == [0.015, 0.008]
    assert any("percent" in n and "vaf_percent" in n for n in r.notes)
    # one value above 1 in a fraction column: the column is likely percent, so the file is refused
    bad = route.read(rows("2026-01-05,TP53,R175H,1", "2026-01-05,ESR1,D538G,0.4%",
                          "2026-01-05,PIK3CA,H1047R,1.5"), filename="x.csv")
    assert not bad.entries and len(bad.rejected) == 1
    why = bad.rejected[0].reason
    assert "row 4" in why and "above 1" in why and "vaf_percent" in why
    over = route.read(rows("2026-01-05,PIK3CA,H1047R,120", head=b"date,gene,change,vaf %\n"))
    assert "above 100 percent" in reasons(over)["row 2"]


@pytest.mark.parametrize("percent", ["0.35", "0.41", "0.57", "0.7", "0.82"])
def test_a_percent_value_at_its_own_limit_is_at_the_limit(percent):
    head = b"date,gene,change,vaf_percent,detected,detection_limit\n"
    limit = round(float(percent) / 100, 6)
    for said in ("yes", ""):
        r = route.read(rows(f"2026-01-05,PIK3CA,H1047R,{percent},{said},{limit}", head=head))
        assert not r.rejected, r.rejected
        [v] = r.entries[0].details["variants"]
        assert v["vaf"] == limit


def test_a_value_below_the_dates_limit_is_tracked_not_found():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.0005", "2026-01-05,ESR1,D538G,0.002,,0.001",
                        head=b"date,gene,change,vaf,detected,detection_limit\n"))
    d = r.entries[0].details
    assert [v["gene"] for v in d["variants"]] == ["ESR1"] and len(d["tracked"]) == 2
    assert r.entries[0].result == "1 of 2 tracked variants detected"
    opt = route.read(rows("2026-01-05,PIK3CA,H1047R,0.0005"), detection_limit=0.001)
    assert opt.entries[0].details["variants"] == []
    assert any("came from the import option, for 1 date" in n for n in opt.notes)
    none = route.read(rows("2026-01-05,PIK3CA,H1047R,0.0005"))
    assert none.entries[0].details["detection_limit"] is None
    assert len(none.entries[0].details["variants"]) == 1  # no limit: the reported value stands


def test_depth_is_kept_on_the_tracked_item_and_a_high_limit_is_noted():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0,0,40,0.08",
                        head=b"date,gene,change,vaf,alt,depth,detection_limit\n"))
    assert r.entries[0].details["tracked"] == [{"gene": "PIK3CA", "change": "p.H1047R",
                                                "depth": 40}]
    assert any("above 0.05" in n and "percent" in n for n in r.notes)


def test_a_percent_and_a_fraction_column_that_disagree_refuse_the_row():
    head = b"date,gene,change,vaf,vaf_percent\n"
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.012,1.2", "2026-01-06,PIK3CA,H1047R,0.012,2",
                        head=head))
    assert len(r.entries) == 1 and r.entries[0].details["variants"][0]["vaf"] == 0.012
    assert "disagree" in reasons(r)["row 3"]


def test_below_the_limit_is_not_detected_and_sets_the_limit():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,<0.1%", "2026-01-05,ESR1,D538G,0",
                        "2026-01-05,TP53,R175H,0.002"))
    d = r.entries[0].details
    assert not r.rejected and d["detection_limit"] == 0.001
    assert [t["gene"] for t in d["tracked"]] == ["PIK3CA", "ESR1", "TP53"]
    assert [v["gene"] for v in d["variants"]] == ["TP53"]


def test_the_detected_column_and_its_agreement_with_the_vaf():
    head = b"date,gene,change,vaf,detected,detection_limit\n"
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,,yes,0.001", "2026-01-05,ESR1,D538G,,no,0.001",
                        "2026-01-05,TP53,R175H,0.0005,yes,0.001",
                        "2026-01-05,AKT1,E17K,0.004,no,0.001", "2026-01-05,KRAS,G12D,,maybe,",
                        "2026-01-05,BRCA2,K3326*,0.001,yes,0.001",
                        "2026-01-05,NRAS,Q61K,<0.1%,yes,0.001", "2026-01-05,BRAF,V600E,0,yes,0.001",
                        head=head))
    d = r.entries[0].details
    # the file's own "yes" stands below the limit too (TP53): the workbench qualifies it
    assert [(v["gene"], v["vaf"]) for v in d["variants"]] == [
        ("PIK3CA", None), ("TP53", 0.0005), ("BRCA2", 0.001)]
    why = reasons(r)
    assert "row 4" not in why and "at or above" in why["row 5"]
    assert "not yes or no" in why["row 6"]
    assert "vaf says not detected" in why["row 8"] and "vaf says not detected" in why["row 9"]
    assert d["rejected"] == 4


def test_a_detected_row_below_the_limit_alone_keeps_its_draw():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.003,yes,0.005",
                        head=b"date,gene,change,vaf,detected,detection_limit\n"))
    assert not r.rejected and len(r.entries) == 1
    d = r.entries[0].details
    assert d["tracked"] == [{"gene": "PIK3CA", "change": "p.H1047R"}]
    assert d["variants"][0]["vaf"] == 0.003


def test_a_tumor_fraction_column_above_one_is_set_aside_and_the_rows_kept():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.01,3", "2026-02-05,PIK3CA,H1047R,0.02,0.5",
                        head=b"date,gene,change,vaf,tumor_fraction\n"), filename="x.csv")
    assert len(r.entries) == 2 and all(e.details["tumor_fraction"] is None for e in r.entries)
    [col] = r.rejected
    assert col.what == "column 'tumor_fraction'" and "tumor_fraction_percent" in col.reason
    assert not any("columns not read" in n for n in r.notes)


def test_bad_rows_are_refused_with_the_row_and_the_reason():
    head = b"date,gene,change,vaf,alt,depth,detection_limit,tumor_fraction,assay\n"
    r = route.read(rows(
        "2026-01-05,PIK3CA,H1047R,0.01,10,1000,0.001,0.02,A",
        "2026-01-05,ESR1,D538G,0.01,30,20,0.001,,A",           # alt > depth
        "2026-01-05,TP53,R175H,0.01,,,0.002,,A",               # a second limit on the date
        "2026-01-05,AKT1,E17K,0.01,,,,0.05,A",                 # a second tumor fraction
        "2026-01-05,KRAS,G12D,0.01,,,,,B",                     # a second assay
        "2026-01-05,PIK3CA,H1047R,0.02,,,,,A",                 # repeated on the date
        "2026-01-05,BRCA1,R71G,nan,,,,,A", "2026-01-05,BRCA1,R71G,inf,,,,,A",
        "2026-01-05,BRCA1,R71G,-0.1,,,,,A", "2026-01-05,BRCA1,R71G,\"6,500\",,,,,A",
        "2026-01-05,BRCA1,R71G,0.01,18.5,,,,A", "2026-01-05,BRCA1,R71G,0.01,,,1,,A",
        "2026-01-05,BRCA1,R71G,0.01,,,,<0.1,A", "2026-01-05,,R71G,0.01,,,,,A",
        "2026-01-05,BRCA 1,R71G,0.01,,,,,A", "2026-13-05,BRCA1,R71G,0.01,,,,,A",
        ",BRCA1,R71G,0.01,,,,,A", "2026-01-05,BRCA1,R71G,,,,,,A", head=head))
    why = reasons(r)
    assert len(r.entries) == 1 and len(r.entries[0].details["tracked"]) == 1
    assert "more than the depth" in why["row 3"]
    assert "detection limit" in why["row 4"] and "differs" in why["row 4"]
    assert "tumor fraction" in why["row 5"] and "assay" in why["row 6"]
    assert "already given" in why["row 7"]
    for n in (8, 9, 10):
        assert "is not a number" in why[f"row {n}"]
    assert "thousands" in why["row 11"] and "whole number" in why["row 12"]
    assert "above 0 and below 1" in why["row 13"] and "not a bound" in why["row 14"]
    assert "gene symbol" in why["row 15"] and "gene symbol" in why["row 16"]
    assert "not a date" in why["row 17"] and "no date" in why["row 18"]
    assert "give a vaf" in why["row 19"]
    assert r.entries[0].details["rejected"] == 15  # those with this date: not rows 17 and 18


def test_wrong_empty_oversized_and_header_only_files_are_refused_not_raised():
    too_long = HEAD + b"2026-01-05,PIK3CA,H1047R,0.01\n" * (route.MAX_ROWS + 1)
    for data in (b"", b"\x89PNG\r\n\x1a\n", b"a" * (MAX_BYTES + 1), too_long, HEAD,
                 b"analyte,value\nCA 15-3,30\n", "not bytes", b"date,gene,change\n"):
        r = route.read(data, filename="x.csv")
        assert not r.entries and len(r.rejected) == 1, data[:20]
    assert "missing column" in route.read(b"date,gene,change\n").rejected[0].reason
    assert "5,000 rows" in route.read(too_long).rejected[0].reason
    assert "twice" in route.read(b"date,gene,gene,change,vaf\n").rejected[0].reason


def test_the_options_fill_rows_that_give_nothing_and_a_bad_default_is_refused():
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.0005"), assay="Panel X",
                   detection_limit=0.001, sample="SYN-P")
    d = r.entries[0].details
    assert d["assay"] == "Panel X" and d["detection_limit"] == 0.001
    assert d["sample"] == "SYN-P 2026-01-05" and r.entries[0].name == "Plasma ctDNA (Panel X)"
    for bad in (0.0, 1.0, 5.0, float("nan"), True):
        assert not route.read(rows("2026-01-05,PIK3CA,H1047R,0.01"),
                              detection_limit=bad).entries
    names = [o.name for o in route.ADAPTER.options]
    assert names == ["assay", "detection_limit", "sample"]


def test_a_relative_file_takes_day_columns_and_refuses_calendar_dates():
    f = new_file("P-1", "Synthetic", "breast", dates="relative")
    r = route.read(rows("30,PIK3CA,H1047R,0.01", head=b"day,gene,change,vaf\n"), file=f)
    assert r.entries[0].date == "2000-01-31" and r.entries[0].details["sample"] == "plasma day 30"
    bad = route.read(rows("2026-01-05,PIK3CA,H1047R,0.01"), file=f)
    assert "day or a month" in reasons(bad)["row 2"]


def test_a_spreadsheet_export_with_semicolons_and_decimal_commas():
    data = b"# exported\ndate;gene;change;vaf\n2026-01-05;PIK3CA;H1047R;0,012\n"
    r = route.read(data)
    assert r.entries[0].details["variants"][0]["vaf"] == 0.012


def test_detection_says_which_files_it_reads():
    assert route._accepts("ctdna.csv", route.EXAMPLE)
    assert route._accepts("x.csv", b"date;gene;change;vaf_percent\n")
    assert not route._accepts("labs.csv", b"date,analyte,value,unit\n")
    assert not route._accepts("x.csv", b"date,gene,change\n")
    assert not route._accepts("x.pdf", route.EXAMPLE)


def test_importing_twice_adds_nothing_and_unknown_columns_are_noted():
    f = new_file("P-1", "Synthetic", "breast", kind="synthetic")
    f, _ = ingest(f, route.read(route.EXAMPLE), "ctDNA")
    again, dup = ingest(f, route.read(route.EXAMPLE), "ctDNA")
    assert again is f and len(dup) == 4
    r = route.read(rows("2026-01-05,PIK3CA,H1047R,0.01,x", head=b"date,gene,change,vaf,colour\n"))
    assert r.notes == ["columns not read: colour"]


def test_a_long_input_is_read_quickly():
    t = time.perf_counter()
    # one cell under the csv module's field limit (131,072 characters), so each row is read
    long_change = route.read(HEAD + b"2026-01-05,PIK3CA," + b"p." + b"A" * 100_000 + b",0.01\n")
    long_gene = route.read(HEAD + b"2026-01-05," + b"G" * 100_000 + b",H1047R,0.01\n")
    long_vaf = route.read(HEAD + b"2026-01-05,PIK3CA,H1047R," + b"<" * 100_000 + b"\n")
    huge = route.read(HEAD + b"2026-01-05,PIK3CA,H1047R," + b"1" * 200_000 + b"\n")
    assert time.perf_counter() - t < 2
    assert "not a readable CSV" in huge.rejected[0].reason and not huge.entries
    for r, said in ((long_change, "is not a protein change"), (long_gene, "is not a gene symbol"),
                    (long_vaf, "is not a number")):
        assert not r.entries and said in r.rejected[0].reason
        assert len(r.rejected[0].reason) < 300  # quotes at most 40 characters of the cell
