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


def test_many_comment_lines_are_skipped_quickly():
    data = b"#\n" * 200_000 + b"date,kind,name\n2026-01-01,event,Synthetic event\n"
    started = time.perf_counter()
    r = timeline_csv.read(data)
    assert time.perf_counter() - started < 0.5
    assert [e.name for e in r.entries] == ["Synthetic event"] and r.rejected == []
