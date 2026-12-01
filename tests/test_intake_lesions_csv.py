"""The lesion measurements CSV route, on hand-written synthetic files."""

import codecs
import time

from tumorkit.intake import MAX_BYTES, ingest, lesions_csv
from tumorkit.model import new_file
from tumorkit.store import Store
from tumorkit.workbench import response

HEAD = b"date,lesion,site,role,node,mm,state,modality\n"


def test_the_example_reads_as_one_scan_per_date_and_the_engine_reads_it():
    r = lesions_csv.read(lesions_csv.EXAMPLE, filename="dir/lesions.csv")
    assert r.rejected == [] and len(r.entries) == 4
    e = r.entries[0]
    assert (e.kind, e.date, e.workbench, e.name) == ("imaging", "2026-01-05", "response",
                                                    "Lesion measurements (CT)")
    assert e.source == "lesions_csv: lesions.csv" and e.result == "target 3, non-target 1"
    assert e.details["lesions"][2] == {"id": "T3", "site": "mediastinal node", "role": "target",
                                       "node": True, "mm": 28.0, "state": "measured"}
    assert e.details["lesions"][3]["state"] == "present"
    file, _ = ingest(new_file("P-0001", "Synthetic example", "breast", kind="synthetic"), r,
                     "lesions")
    assert [p["response"] for p in response.timepoints(file)] == ["PR", "PR", "PD"]
    assert [p["target_sum"] for p in response.timepoints(file)] == [65, 60, 75]
    assert lesions_csv.ADAPTER.accepts("lesions.csv", lesions_csv.EXAMPLE[:4096])
    assert not lesions_csv.ADAPTER.accepts("labs.csv", b"date,analyte,value,unit\n")


def test_a_spreadsheet_export_with_semicolons_and_decimal_commas():
    data = codecs.BOM_UTF8 + (b"Date;Lesion ID;Role;Node;Size (mm);State\r\n"
                              b"2026-01-05;T1;Target;no;12,5;\r\n\r\n"
                              b"2026-01-05;N1;non target;yes;;present\r\n")
    r = lesions_csv.read(data)
    assert r.rejected == [] and len(r.entries) == 1
    les = r.entries[0].details["lesions"]
    assert les[0]["mm"] == 12.5 and les[1]["role"] == "non-target" and les[1]["node"] is True
    assert [x["state"] for x in les] == ["measured", "present"]
    assert r.entries[0].details["modality"] is None and r.entries[0].name == "Lesion measurements"


def test_bad_rows_are_refused_with_the_row_and_the_reason():
    data = HEAD + (b"2026-01-05,T1,liver,target,no,20,,CT\n"
                   b"2026-01-05,T1,liver,target,no,21,,CT\n"       # repeated on one date
                   b"2026-01-05,T2,liver,target,no,-3,,CT\n"
                   b"2026-01-05,T3,liver,target,no,inf,,CT\n"
                   b"2026-01-05,T4,liver,target,no,nan,,CT\n"
                   b"2026-01-05,T5,liver,primary,no,20,,CT\n"
                   b"2026-01-05,T6,liver,target,maybe,20,,CT\n"
                   b"2026-01-05,T7,liver,target,no,20,unequivocal progression,CT\n"
                   b"2026-01-05,T8,liver,target,no,,,CT\n"
                   b"soon,T9,liver,target,no,20,,CT\n"
                   b'2026-01-05,T10,liver,target,no,"6,500",,CT\n'
                   b"2026-01-05,T11,liver,target,no,big,,CT\n"
                   b"2026-01-05,,liver,target,no,20,,CT\n"
                   b"2026-01-05,T12,liver,target,no,4,absent,CT\n"
                   b"2026-01-05,T13,liver,target,no,,too small to measure,CT\n"
                   b"2026-01-05,T14,liver,target,no,,Measured,CT\n"
                   b",,,,,,,\n"                                     # blank: skipped
                   b"2026-03-05,T1,liver,target,no,,Too Small,CT\n")
    r = lesions_csv.read(data)
    reasons = {x.what: x.reason for x in r.rejected}
    assert list(reasons) == [f"row {n}" for n in range(3, 18)]
    assert "an absent lesion counts 0 mm" in reasons["row 15"]
    assert "'too small to measure' is not one of measured, too small" in reasons["row 16"]
    assert "needs its size in mm" in reasons["row 17"]
    assert "already given for this date (row 2)" in reasons["row 3"]
    assert "below 0" in reasons["row 4"]
    assert "not a finite number" in reasons["row 5"] and "not a finite number" in reasons["row 6"]
    assert "'primary' is not one of target, non-target, new" in reasons["row 7"]
    assert "not yes or no" in reasons["row 8"]
    assert "for a target lesion" in reasons["row 9"]
    assert "needs its size in mm" in reasons["row 10"]
    assert "not a date" in reasons["row 11"]
    assert "thousands" in reasons["row 12"] and "not a number" in reasons["row 13"]
    assert reasons["row 14"] == "no lesion id"
    assert [e.date for e in r.entries] == ["2026-01-05", "2026-03-05"]
    assert r.entries[1].details["lesions"][0]["state"] == "too small"


def test_wrong_empty_oversized_and_header_only_files_are_refused_not_raised():
    too_long = HEAD + b'2026-01-05,"' + b"T" * 200_000 + b'",liver,target,no,20,,CT\n'
    for data in (b"", b"\x89PNG\r\n\x1a\n", b"a" * (MAX_BYTES + 1), too_long, HEAD,
                 b"date,analyte,value,unit\n2026-01-05,CEA,3.6,ng/mL\n", "text, not bytes"):
        r = lesions_csv.read(data, filename="x.csv")
        assert r.entries == [] and len(r.rejected) == 1
    assert "missing column(s): lesion, role" in lesions_csv.read(
        b"date,analyte,value,unit\n2026-01-05,CEA,3.6,ng/mL\n").rejected[0].reason


def test_a_long_input_is_read_quickly():
    rows = b"".join(b"2026-01-05,T%d,liver   ,target,no,20,   MEASURED   ,CT\n" % i
                    for i in range(4000))
    start = time.perf_counter()
    r = lesions_csv.read(HEAD + rows)
    assert time.perf_counter() - start < 5 and len(r.entries[0].details["lesions"]) == 4000


def test_a_relative_file_takes_day_columns_and_refuses_calendar_dates():
    f = new_file("P-0001", "Synthetic example", "breast", kind="synthetic", dates="relative")
    data = (b"day,lesion,role,mm\n0,T1,target,40\n56,T1,target,26\n")
    r = lesions_csv.read(data, file=f)
    assert [e.date for e in r.entries] == ["2000-01-01", "2000-02-26"] and r.rejected == []
    r = lesions_csv.read(b"date,lesion,role,mm\n2026-01-05,T1,target,40\n", file=f)
    assert r.entries == [] and "give a day or a month" in r.rejected[0].reason


def test_unknown_columns_are_noted_and_importing_twice_adds_nothing(tmp_path):
    data = b"date,lesion,role,mm,reader\n2026-01-05,T1,target,40,Dr X\n"
    r = lesions_csv.read(data)
    assert r.notes == ["columns not read: reader"]
    file = Store(tmp_path).new("Synthetic example", "breast", kind="synthetic")
    once, _ = ingest(file, lesions_csv.read(data), "lesions")
    twice, already = ingest(once, lesions_csv.read(data), "lesions again")
    assert twice == once and len(already) == 1
