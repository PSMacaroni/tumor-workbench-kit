import codecs
import time

from tumorkit.intake import ingest, timeline_csv
from tumorkit.model import new_file
from tumorkit.store import Store


def test_a_treatment_cannot_end_before_it_starts():   # Review Focus 4
    data = (b"date,kind,name,end date\n2026-03-01,treatment,Letrozole,2026-01-01\n"
            b"2026-03-01,treatment,Letrozole,\n")
    r = timeline_csv.read(data)
    assert len(r.entries) == 1 and "before" in r.rejected[0].reason
    assert r.rejected[0].what == "row 2"


def test_a_spreadsheet_export_parses():               # Review Focus 2
    data = ("﻿date;kind;name;end date;intent;note\r\n"
            "2025-12-01;treatment;FOLFOX;2026-05-15;adjuvant;synthetic example\r\n"
            "2025-11-20;procedure;Sigmoid colectomy;;;\r\n\r\n\r\n").encode()
    r = timeline_csv.read(data, filename="timeline.csv")
    assert r.rejected == [] and [e.kind for e in r.entries] == ["treatment", "procedure"]
    t = r.entries[0]
    assert (t.date, t.end_date, t.details) == (
        "2025-12-01", "2026-05-15", {"intent": "adjuvant", "note": "synthetic example"})
    tabbed = timeline_csv.read(b"date\tkind\tname\n2026-01-01\tevent\tSynthetic event\n")
    assert tabbed.entries[0].name == "Synthetic event"


def test_bad_rows_are_refused_with_the_row_and_the_reason():
    data = (b"date,kind,name\n2026-01-01,event,Fine\n2026-01-02,lab,CEA\n"
            b"soon,event,Later\n2026-01-03,event,\n")
    r = timeline_csv.read(data)
    assert len(r.entries) == 1 and [x.what for x in r.rejected] == ["row 3", "row 4", "row 5"]
    [long] = timeline_csv.read(b"date,kind,name\n2026-01-01," + b"k" * 5000 + b",x\n").rejected
    assert "k" * 40 in long.reason and "k" * 41 not in long.reason
    assert "no kind or name column" in timeline_csv.read(b"date,what\n2026-01-01,x\n") \
        .rejected[0].reason


def test_offsets_and_importing_twice(tmp_path):        # Review Focus 1
    rel = new_file("T-1", "r", "breast", dates="relative")
    assert timeline_csv.read(b"day,kind,name\n10,event,Synthetic event\n", file=rel) \
        .entries[0].date == "2000-01-11"
    f = Store(tmp_path).new("First", "breast")
    r = timeline_csv.read(timeline_csv.ADAPTER.example)
    assert r.entries and r.rejected == []
    g, _ = ingest(f, r, "timeline")
    h, dup = ingest(g, timeline_csv.read(timeline_csv.ADAPTER.example), "timeline again")
    assert h == g and len(dup) == len(r.entries)


def test_comments_end_offsets_unknown_columns_and_no_rows():
    example = timeline_csv.ADAPTER.example
    assert example.startswith(b"# Synthetic example, written by hand")
    assert timeline_csv.ADAPTER.accepts("timeline.csv", example)
    assert timeline_csv.ADAPTER.accepts("timeline.csv", codecs.BOM_UTF8 + example)
    rel = new_file("T-1", "r", "breast", dates="relative")
    data = b"# synthetic\nday,kind,name,end day\n10,treatment,Synthetic regimen,40\n"
    e = timeline_csv.read(data, file=rel).entries[0]
    assert (e.date, e.end_date) == ("2000-01-11", "2000-02-10")
    r = timeline_csv.read(b"start date,kind,name,end-date\n2026-01-01,event,Synthetic,x\n")
    assert len(r.entries) == 1 and "start date" in r.notes[0] and "end-date" in r.notes[0]
    assert "no rows" in timeline_csv.read(b"date,kind,name\n\n").rejected[0].reason


def test_event_type_and_treatment_drugs_line_and_stop_reason():
    data = (b"date,kind,name,end date,type,drugs,line,stopped for\n"
            b"2025-01-10,event,Synthetic diagnosis,,Diagnosis,,,\n"
            b"2025-02-01,treatment,Synthetic doublet,2025-06-01,,drug a; drug b ;,2,Progression\n"
            b"2025-07-01,event,Synthetic follow-up,,last  contact,,,\n"
            b"2025-08-01,procedure,Synthetic surgery,,,,,\n")
    r = timeline_csv.read(data)
    assert r.rejected == [] and r.notes == []
    dx, tx, seen, op = r.entries
    assert dx.details == {"note": "", "type": "diagnosis"}
    assert seen.details["type"] == "last contact"
    assert tx.details == {"intent": "", "note": "", "drugs": ["drug a", "drug b"], "line": 2,
                          "stopped_for": "progression"}
    assert op.details == {"note": ""}


def test_bad_values_in_the_new_columns_refuse_the_row_with_the_reason():
    data = (b"date,kind,name,type,drugs,line,stopped for\n"
            b"2025-01-10,event,A,cured,,,\n"           # row 2: not an event type
            b"2025-01-10,treatment,B,,,0,\n"           # row 3: line from 1
            b"2025-01-10,treatment,C,,,1.5,\n"         # row 4: a whole number
            b"2025-01-10,treatment,D,,,,bored\n"       # row 5: not a stop reason
            b"2025-01-10,treatment,E,,; ;,,\n"         # row 6: no drug named
            b"2025-01-10,treatment,F,death,,,\n"       # row 7: a type on a treatment
            b"2025-01-10,event,G,,x,,\n"               # row 8: drugs on an event
            b"2025-01-10,treatment,H,,,1000,\n"        # row 9: too large a line
            b"2025-01-10,event,I,death,,,\n")          # row 10: fine
    r = timeline_csv.read(data)
    assert [e.name for e in r.entries] == ["I"]
    why = {x.what: x.reason for x in r.rejected}
    assert "'cured' is not one of diagnosis" in why["row 2"]
    assert "whole number" in why["row 3"] and "whole number" in why["row 4"]
    assert "'bored' is not one of progression" in why["row 5"]
    assert "names no drug" in why["row 6"]
    assert "type is read only on a row of kind event" in why["row 7"]
    assert "drugs is read only on a row of kind treatment" in why["row 8"]
    assert "row 9" in why
    [long] = timeline_csv.read(b"date,kind,name,type\n2025-01-10,event,A," + b"t" * 5000
                               + b"\n").rejected
    assert "t" * 40 in long.reason and "t" * 41 not in long.reason


def test_a_row_with_more_cells_than_the_header_is_refused():
    data = (b"date;kind;name;drugs\n"
            b"2025-02-01;treatment;Synthetic doublet;drug a;drug b\n"       # row 2: not quoted
            b'2025-03-01;treatment;Synthetic doublet;"drug a;drug b"\n'     # row 3: quoted
            b"2025-04-01;event;Synthetic event;;\n")                        # row 4: empty extra
    r = timeline_csv.read(data)
    assert [x.what for x in r.rejected] == ["row 2"]
    assert "a value under no named column (4 named columns" in r.rejected[0].reason
    assert "must be in quotes" in r.rejected[0].reason
    assert [e.details.get("drugs") for e in r.entries] == [["drug a", "drug b"], None]


def test_a_header_ending_in_the_delimiter_loses_no_drug():
    data = (b"date;kind;name;drugs;\n"
            b"2025-02-01;treatment;Synthetic doublet;drug a;drug b\n"       # row 2: drug b unnamed
            b"2025-03-01;treatment;Synthetic single;drug a;\n"              # row 3: padded, fine
            b"2025-04-01;treatment;Synthetic padded;drug a;;;\n")           # row 4: padded, fine
    r = timeline_csv.read(data)
    assert [x.what for x in r.rejected] == ["row 2"]
    assert "under no named column" in r.rejected[0].reason
    assert [e.details["drugs"] for e in r.entries] == [["drug a"], ["drug a"]]


def test_files_without_the_new_columns_read_as_before():
    r = timeline_csv.read(timeline_csv.ADAPTER.example)
    assert [e.details for e in r.entries] == [
        {"note": "synthetic example written by hand"},
        {"intent": "adjuvant", "note": "synthetic example"}, {"note": "synthetic example"}]


def test_many_comment_lines_are_skipped_quickly():
    data = b"#\n" * 200_000 + b"date,kind,name\n2026-01-01,event,Synthetic event\n"
    started = time.perf_counter()
    r = timeline_csv.read(data)
    assert time.perf_counter() - started < 0.5
    assert [e.name for e in r.entries] == ["Synthetic event"] and r.rejected == []
