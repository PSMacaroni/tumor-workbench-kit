"""Patient JSON: a whole file exported by the kit, read back as a new file."""

from __future__ import annotations

import json

from tumorkit.intake import Adapter, Result, check_size, decode, refused, register
from tumorkit.model import Entry, PatientFile, add_version, new_file

_STAMP = "2026-01-01T00:00:00+00:00"
EXAMPLE = json.dumps(add_version(
    new_file("S-0001", "Synthetic example written by hand", "breast", kind="synthetic",
             now=_STAMP),
    [Entry(kind="event", name="Synthetic example event", date="2026-01-05", source="typed",
           details={"note": "synthetic example"})], "one event", now=_STAMP).to_dict(),
    indent=1).encode()


def read(data, *, filename="", file=None) -> Result:
    """``Result.new_file`` from an exported file; a field that is wrong is refused by name."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    try:
        doc = json.loads(decode(data))
    except ValueError as err:  # json.JSONDecodeError
        return refused(filename, f"not JSON ({err})")
    try:
        return Result(new_file=PatientFile.from_dict(doc))
    except ValueError as err:
        return refused(filename, str(err))


ADAPTER = register(Adapter(
    "patient_json", "Patient file (JSON)", lambda name, head: b'"schema"' in head, read, EXAMPLE,
    "patient_example.json", about="A whole patient file exported by the kit, as a new file."))
