# Adding a way in

An intake route turns one kind of input into entries of a patient file. Adding one takes a
module, one line in a list, and tests. The example here reads body weight and performance status
from a CSV. `tests/test_guides.py` runs both code blocks on this page, so they stay correct.

## 1. Write the module

`tumorkit/intake/vitals_csv.py`:

```python
"""Vitals as CSV: date, measure, value. One "record" entry per accepted row."""
from __future__ import annotations

import csv
import io
import math

from tumorkit.intake import (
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

MEASURES = {"weight": "kg", "ecog": ""}


def read(data, *, filename="", file=None) -> Result:
    try:
        check_size(data, what="vitals file")
    except ValueError as err:
        return refused(filename, str(err))
    reader = csv.DictReader(io.StringIO(decode(data)))
    try:
        rows = list(reader)
    except csv.Error as err:  # a field too long, for one
        return refused(filename, f"not a readable CSV ({err})")
    if not {"date", "measure", "value"} <= set(reader.fieldnames or ()):
        return refused(filename, "needs the columns date, measure and value")
    result = Result()
    for n, row in enumerate(rows, start=2):  # the header is row 1
        try:
            when = resolve_when(file, date=row["date"])
            measure = (row["measure"] or "").strip().lower()
            if measure not in MEASURES:  # a bad value is quoted, at most 40 characters of it
                raise ValueError(f"{str(row['measure'])[:40]!r} is not one of "
                                 f"{', '.join(MEASURES)}")
            value = float(row["value"])
            if not math.isfinite(value):
                raise ValueError(f"{row['value'][:40]!r} is not a finite number")
        except (TypeError, ValueError) as err:
            result.rejected.append(Rejected(f"row {n}", str(err)))
            continue
        unit = MEASURES[measure]
        result.entries.append(Entry(
            kind="record", name=measure, date=when, result=f"{value:g} {unit}".strip(),
            details={"value": value, "unit": unit}, source=f"vitals CSV: {filename}"))
    return result


ADAPTER = register(Adapter(
    key="vitals_csv", title="Vitals (CSV)", read=read,
    accepts=lambda name, head: name.lower().endswith(".csv") and b"measure" in head.lower(),
    example=b"date,measure,value\n2026-01-05,weight,71.5\n2026-01-05,ecog,1\n",
    example_name="vitals.csv", about="Body weight and performance status over time."))
```

What the contract asks of every route:

- `read(data, *, filename="", file=None, **options)` returns a `Result`. It **never raises** on
  bad input. A file it cannot use at all comes back as `refused(filename, reason)`; a row it
  cannot use goes into `result.rejected` with the row and the reason. That includes what the
  parser raises (`csv.Error` for a field too long) and a number that is not finite ("inf",
  "nan"). A reason quotes at most 40 characters of a bad value.
- Check the size first (`check_size`) and decode text with `decode` (it handles the byte-order
  mark a spreadsheet adds).
- Turn dates into the file's kind of date with `resolve_when(file, date=..., day=..., month=...)`.
  It refuses a calendar date for a relative file and an offset for a file with no anchor.
- Fill `Entry.details` the way the table in `tumorkit/model.py` says for that kind, because a
  workbench will read it. Set `Entry.workbench` to the key of the workbench that opens it, or
  leave it empty.
- `Entry.source` says where the entry came from: the route and the file's name. Never an
  identifier from inside the file.
- An optional package is imported inside `read`, and a missing one is a refusal that names it.
- A file to keep (a scan, an image): set `details["attachment"] = "blob:0"` and put the bytes in
  `result.blobs["blob:0"]`. `ingest` stores it.

## 2. Add its name to `ROUTES`

In `tumorkit/intake/__init__.py`, add `"vitals_csv"` to `ROUTES`. The `ADAPTER`'s `key` must be
the module's name, `"vitals_csv"` here: `load_all()` imports each module named in `ROUTES` and
looks its adapter up by that name. `load_all()` and `detect()` now know it, and the app's Import
screen and Methods page list it without another change.

A route with options of its own (a date, a sample name, a kind of sample) declares them on its
`Adapter`: `options=(Option("sample", "Sample name"), Option("purity", "Tumor purity",
"number"), Option("sample_type", "Sample type", "choice", ("tissue", "plasma")), Option("date",
"Date, when the file gives none", "date"))`, with `Option` imported from `tumorkit.intake`. The
kinds are `text`, `number` (always passed as a float), `choice` (with its `choices`), `genes` (a
comma list, passed as a list or None) and `date` (drawn as the screen's date widget, or its day
widget for a relative file, passed as `date` or `day`, so a date option is named `date` and
`read` takes both `date` and `day` keywords, or a relative file's import hits a TypeError). No
other option may be named `date`, `day` or `month`, nor `data`, `file` or `filename`, which
`read` takes already.
The Import screen draws them and passes each one that is filled in to `read` as a keyword
argument, so `read` gives every option a default. Without them, the app calls `read` with none.

## 3. Test it

```python
from tumorkit.intake import MAX_BYTES, ingest, vitals_csv
from tumorkit.store import Store

GOOD = b"date,measure,value\n2026-01-05,weight,71.5\n2026-02-05,ecog,1\n"


def test_reads_good_rows_and_refuses_bad_ones():
    r = vitals_csv.read(GOOD + b"2026-03-05,height,180\nsoon,weight,70\n2026-04-05,weight,inf\n",
                        filename="vitals.csv")
    assert [e.name for e in r.entries] == ["weight", "ecog"]
    assert [x.what for x in r.rejected] == ["row 4", "row 5", "row 6"]
    assert "finite" in r.rejected[2].reason


def test_wrong_empty_and_oversized_files_are_refused_not_raised():
    too_long = b'date,measure,value\n2026-01-05,weight,"' + b"7" * 200_000 + b'"\n'  # csv.Error
    for data in (b"", b"\x89PNG\r\n", b"a" * (MAX_BYTES + 1), too_long):
        r = vitals_csv.read(data, filename="x")
        assert r.entries == [] and r.rejected


def test_importing_twice_adds_nothing(tmp_path):
    file = Store(tmp_path).new("Example", "breast")
    once, _ = ingest(file, vitals_csv.read(GOOD), "vitals")
    twice, already = ingest(once, vitals_csv.read(GOOD), "vitals again")
    assert twice == once and len(already) == 2
```

Every route in the kit has these three kinds of test: good and bad rows, files that are wrong,
empty or too large, and the same file twice.

## 4. Say what it keeps

Add a row to the table in `docs/architecture.md`. If the input can hold personal data, add what
the route keeps and what it never reads to `docs/privacy.md`, and write a test that proves it:
feed it an identifier, save the file, and check the saved text.
