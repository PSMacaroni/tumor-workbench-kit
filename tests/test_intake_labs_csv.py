import codecs

import pytest

from tumorkit.intake import MAX_BYTES, ingest, labs_csv
from tumorkit.intake import labs_reference as ref
from tumorkit.model import new_file
from tumorkit.store import Store


def test_a_spreadsheet_export_parses():          # Review Focus 2
    data = codecs.BOM_UTF8 + (b"date;analyte;value;unit;reference interval\r\n"
                              b"2026-01-05;CEA;3,6;ng/mL;<5\r\n\r\n")
    r = labs_csv.read(data, filename="labs.csv")
    assert len(r.entries) == 1 and r.entries[0].details["value"] == 3.6 and r.rejected == []
    assert r.entries[0].details["high"] == 5.0 and r.entries[0].source == "labs_csv: labs.csv"
    assert r.entries[0].details["reported"] == "3,6 ng/mL"   # as the file gave it


def test_a_thousands_separator_is_refused_not_read_as_a_decimal():
    tsv = (b"date\tanalyte\tvalue\tunit\n2026-01-05\tWBC\t6,500\tcells/uL\n"
           b"2026-01-05\tCEA\t0,125\tng/mL\n")
    r = labs_csv.read(tsv)
    assert [e.details["value"] for e in r.entries] == [0.125]          # a leading zero: decimal
    assert r.rejected[0].what == "row 2" and "thousands" in r.rejected[0].reason
    semi = (b"date;analyte;value;unit;reference interval\n"
            b"2026-01-05;Platelets;250.000;/uL;\n"
            b"2026-01-05;Platelets;1.234,5;/uL;\n"
            b"2026-01-05;Platelets;250;x10^9/L;150.000-400.000\n")
    r = labs_csv.read(semi)
    assert r.entries == [] and [x.what for x in r.rejected] == ["row 2", "row 3", "row 4"]
    assert all("thousands" in x.reason for x in r.rejected)
    quoted = b'date,analyte,value,unit\n2026-01-05,WBC,"6,500",cells/uL\n'
    assert "thousands" in labs_csv.read(quoted).rejected[0].reason


def test_a_non_finite_or_reversed_reference_is_refused():
    data = (b"date,analyte,value,unit,reference interval\n"
            b"2026-01-05,CEA,3.6,ng/mL,nan\n2026-01-05,CEA,3.6,ng/mL,>inf\n"
            b"2026-01-05,CEA,3.6,ng/mL,5-3\n")
    r = labs_csv.read(data)
    reasons = [x.reason for x in r.rejected]
    assert r.entries == [] and len(reasons) == 3
    assert "not a finite number" in reasons[0] and "not a finite number" in reasons[1]
    assert "runs backwards" in reasons[2]


def test_tabs_take_decimal_commas_and_commas_do_not():
    tsv = b"date\tmarker\tvalue\tunit\n2026-01-05\tCEA\t3,6\tng/mL\n"
    assert labs_csv.read(tsv).entries[0].details["value"] == 3.6
    csv = b'date,marker,value,unit\n2026-01-05,CEA,"3,6",ng/mL\n'
    r = labs_csv.read(csv)
    assert r.entries == [] and r.rejected[0].what == "row 2"
    assert "not a number" in r.rejected[0].reason


def test_bad_rows_are_refused_with_the_row_and_the_reason():
    data = (b"date,analyte,value,unit\n2026-01-05,CEA,high,ng/mL\nsoon,CEA,3.6,ng/mL\n"
            b"2026-01-06,CEA,3.6,ng/mL\n")
    r = labs_csv.read(data)
    assert len(r.entries) == 1 and [x.what for x in r.rejected] == ["row 2", "row 3"]
    assert "not a number" in r.rejected[0].reason and "not a date" in r.rejected[1].reason


def test_each_kind_of_bad_row_says_why():
    data = (b"date,test,value,unit,reference limit\n"
            b"2026-01-05,CEA,3.6,mmol/L,\n"          # a unit the table cannot convert for CEA
            b"2026-01-05,Ferritin,40,,\n"            # not in the table and no unit
            b"2026-01-05,Ferritin,40,ng/mL,\n"
            b"2026-01-06,Ferritin,90,ug/L,\n"        # a second unit for an unlisted analyte
            b"2026-01-05,CA 15-3,-2,U/mL,\n"
            b"2026-01-05,CA 15-3,44,U/mL,lots\n"
            b"2026-01-05,,44,U/mL,\n")
    r = labs_csv.read(data)
    assert [e.name for e in r.entries] == ["Ferritin"]
    reasons = {x.what: x.reason for x in r.rejected}
    assert "not one the reference table converts for CEA" in reasons["row 2"]
    assert "needs a unit" in reasons["row 3"] and "differs" in reasons["row 5"]
    assert "not above 0" in reasons["row 6"] and "not a number or an interval" in reasons["row 7"]
    assert reasons["row 8"] == "no analyte name"


def test_a_file_without_the_columns_or_the_rows_is_refused():
    assert "missing column(s): value" in labs_csv.read(b"date,analyte,unit\n2026-01-05,CEA,ng/mL\n",
                                                       filename="a.csv").rejected[0].reason
    no_time = labs_csv.read(b"analyte,value,unit\nCEA,3,ng/mL\n")
    assert "month, day or date" in no_time.rejected[0].reason
    r = labs_csv.read(b"date,analyte,value,unit\n\n", filename="a.csv")
    assert r.rejected[0].what == "a.csv" and "no rows" in r.rejected[0].reason


def test_known_analytes_are_converted_and_others_kept_as_reported():
    r = labs_csv.read(labs_csv.ADAPTER.example)
    assert r.rejected == [] and len(r.entries) >= 8
    by = {(e.name, e.date): e.details for e in r.entries}
    ca = by[("Calcium (total)", "2026-01-05")]           # 2.58 mmol/L, the lab's own 2.15-2.55
    assert (ca["value"], ca["unit"], ca["known"], ca["reported"]) == (10.34, "mg/dL", True,
                                                                       "2.58 mmol/L")
    assert (ca["low"], ca["high"], ca["ref_source"]) == (8.617, 10.22, "the lab report")
    hb = by[("Hemoglobin", "2026-01-05")]                # no interval given: the table's
    assert hb["ref_source"] == "reference table" and "Mayo Clinic Laboratories" in hb["ref_cite"]
    glucose = by[("Glucose", "2026-01-05")]
    assert (glucose["known"], glucose["unit"], glucose["high"]) == (False, "mmol/L", 5.5)
    ldh = by[("LDH", "2026-03-02")]
    assert (ldh["low"], ldh["high"], ldh["ref_source"]) == (122.0, 222.0, "reference table")
    assert r.entries[0].workbench == "labs" and r.entries[0].kind == "lab"


def test_importing_twice_adds_nothing(tmp_path):  # Review Focus 1
    f = Store(tmp_path).new("First", "breast")
    r = labs_csv.read(labs_csv.ADAPTER.example)
    g, _ = ingest(f, r, "labs")
    h, dup = ingest(g, labs_csv.read(labs_csv.ADAPTER.example), "labs again")
    assert h == g and len(dup) == len(r.entries) and len(g.active) == len(r.entries) > 0


def test_offsets_need_a_relative_file_or_an_anchor():
    data = b"month,analyte,value,unit\n4,CEA,3.6,ng/mL\n"
    assert labs_csv.read(data).entries == [] and "anchor" in labs_csv.read(data).rejected[0].reason
    rel = new_file("T-1", "r", "breast", dates="relative")
    assert labs_csv.read(data, file=rel).entries[0].date == "2000-05-02"   # 4 months = 122 days
    assert labs_csv.read(b"day,analyte,value,unit\n120,CEA,3.6,ng/mL\n",
                         file=rel).entries[0].date == "2000-04-30"
    cal = b"date,analyte,value,unit\n2026-01-05,CEA,3.6,ng/mL\n"
    assert "not a calendar date" in labs_csv.read(cal, file=rel).rejected[0].reason


def test_comment_lines_before_the_header_are_skipped():
    assert labs_csv.ADAPTER.example.startswith(b"# Synthetic")
    assert labs_csv.ADAPTER.accepts("labs.csv", labs_csv.ADAPTER.example)
    assert not labs_csv.ADAPTER.accepts("notes.txt", b"just words")


def test_wrong_empty_and_oversized_files_are_refused_not_raised():   # Review Focus 5
    from tumorkit.intake import document, imaging_report, variants
    for mod in (labs_csv, variants, document, imaging_report):
        for data in (b"", b"\x89PNG\r\n\x1a\n" + b"\x00" * 64):
            r = mod.read(data, filename="x")
            assert r.entries == [] and r.rejected
    assert "too large" in labs_csv.read(b"a" * (MAX_BYTES + 1)).rejected[0].reason


def test_the_reference_table_converts_and_cites():
    assert ref.canonical("ca15-3", 44, "kU/L") == ("CA 15-3", 44.0, "U/mL", True)
    assert ref.canonical("Creatinine", 72, "µmol/L")[1:] == (0.8143, "mg/dL", True)
    assert ref.canonical("Ferritin", 40, " ng/mL ") == ("Ferritin", 40.0, "ng/mL", False)
    with pytest.raises(ValueError, match="converts for CEA"):
        ref.canonical("CEA", 3.6, "mmol/L")
    low, high, cite = ref.reference("Alkaline phosphatase")
    assert (low, high) == (35.0, 129.0) and "wider of the female" in cite and "8340" in cite
    assert ref.reference("Ferritin") is None
    assert set(ref.ANALYTES["CA 15-3"]["why"]) == {"breast"}   # breast text is keyed by cancer
    assert set(ref.ANALYTES["LDH"]["why"]) == {"general"}
    e = ref.lab_entry("CA 15-3", 44, "U/mL", date="2026-01-05")
    assert e.result == "44 U/mL (reference below 30)"
    assert e.details["ref_source"] == "reference table"
    assert ref.ANALYTES["Calcium (total)"]["why"]["general"][1] == (
        f"{ref.STEWART_2005}; {ref.ESMO_2011}")
    assert ref.PAYNE_1973.endswith("after adjustment the 95% limits matched the normal range")


def test_lab_entry_refuses_what_would_break_a_file():   # every route builds labs through it
    for kw, words in (({"value": 10 ** 400}, "too large"),
                      ({"high": float("nan")}, "not a finite number"),
                      ({"low": float("inf")}, "not a finite number"),
                      ({"low": 5, "high": 3}, "runs backwards"),
                      ({"value": "high"}, "not a finite number")):
        args = {"value": 3.6, **kw}
        with pytest.raises(ValueError, match=words):
            ref.lab_entry("CEA", args.pop("value"), "ng/mL", **args)
    # finite as reported, not once converted (calcium: 4.008 mg/dL per mmol/L)
    for kw in ({"value": 1e308}, {"value": 2.5, "low": 2.1, "high": 1e308}):
        args = dict(kw)
        with pytest.raises(ValueError, match="once converted"):
            ref.lab_entry("Calcium", args.pop("value"), "mmol/L", **args)


def test_refusals_quote_at_most_40_characters_of_a_bad_value():
    long = "x" * 5000
    with pytest.raises(ValueError) as refusal:
        ref.lab_entry("CEA", 3.6, long)
    assert "x" * 41 not in str(refusal.value) and "x" * 40 in str(refusal.value)
    rows = (f"2026-01-05,CEA,{long},ng/mL,\n2026-01-05,CEA,3.6,ng/mL,{long}\n"
            f"2026-01-05,Glucose,5,mmol/L,\n2026-01-05,Glucose,5,{long},\n"
            f"2026-01-05,CEA,\"1{',000' * 2000}\",ng/mL,\n")
    r = labs_csv.read(("date,analyte,value,unit,reference interval\n" + rows).encode(),
                      filename="labs.csv")
    assert [x.what for x in r.rejected] == ["row 2", "row 3", "row 5", "row 6"], r.rejected
    for x in r.rejected:
        assert "x" * 41 not in x.reason and len(x.reason) < 250, x.reason
