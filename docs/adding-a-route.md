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
    rows = csv.DictReader(io.StringIO(decode(data)))
    if not {"date", "measure", "value"} <= set(rows.fieldnames or ()):
        return refused(filename, "needs the columns date, measure and value")
    result = Result()
    for n, row in enumerate(rows, start=2):  # the header is row 1
        try:
            when = resolve_when(file, date=row["date"])
            measure = (row["measure"] or "").strip().lower()
            if measure not in MEASURES:
                raise ValueError(f"{row['measure']!r} is not one of {', '.join(MEASURES)}")
            value = float(row["value"])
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
  cannot use goes into `result.rejected` with the row and the reason.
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

In `tumorkit/intake/__init__.py`, add `"vitals_csv"` to `ROUTES`. `load_all()` and `detect()` now
know it, and the app's Import screen and Methods page list it without another change.

## 3. Test it

```python
from tumorkit.intake import MAX_BYTES, ingest, vitals_csv
from tumorkit.store import Store

GOOD = b"date,measure,value\n2026-01-05,weight,71.5\n2026-02-05,ecog,1\n"


def test_reads_good_rows_and_refuses_bad_ones():
    r = vitals_csv.read(GOOD + b"2026-03-05,height,180\nsoon,weight,70\n", filename="vitals.csv")
    assert [e.name for e in r.entries] == ["weight", "ecog"]
    assert [x.what for x in r.rejected] == ["row 4", "row 5"]


def test_wrong_empty_and_oversized_files_are_refused_not_raised():
    for data in (b"", b"\x89PNG\r\n", b"a" * (MAX_BYTES + 1)):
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
