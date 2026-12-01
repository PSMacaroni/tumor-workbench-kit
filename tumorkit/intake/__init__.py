"""Intake: the ways patient information gets into a file.

Each route is a module in this package with ``read(data, *, filename="", file=None, **options)``
returning a ``Result``, and ``ADAPTER = register(Adapter(...))`` as its last line. A route checks
its input where it enters: it never raises on bad input, it returns what it accepted and lists
what it refused with the reason. ``ingest`` turns a ``Result`` into a new version of a file.

To add a route: write the module, add its name to ``ROUTES`` (docs/adding-a-route.md).
"""

from __future__ import annotations

import importlib
import json
import math
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from datetime import date

from tumorkit.model import (
    DAYS_PER_MONTH,
    IMPLEMENTED,
    PatientFile,
    add_version,
    from_offset,
    jsonable,
)
from tumorkit.store import attachment_path

MAX_BYTES = 20 * 1024 * 1024
ROUTES = ("labs_csv", "variants", "document", "imaging_report", "fhir", "form", "dicom", "image",
          "timeline_csv", "patient_json", "lesions_csv", "cbioportal", "copy_number",
          "ctdna_csv", "omics_table")
ALREADY = "already in the file"


@dataclass(frozen=True)
class Rejected:
    what: str    # the row, resource or file that was refused
    reason: str


@dataclass
class Result:
    entries: list = field(default_factory=list)   # accepted, without ids
    rejected: list = field(default_factory=list)
    profile: dict = field(default_factory=dict)   # profile fields to merge into the file
    notes: list = field(default_factory=list)     # things the person should know
    blobs: dict = field(default_factory=dict)     # "blob:<n>" -> bytes an entry wants kept
    new_file: PatientFile | None = None           # a whole file (the patient_json route)


OPTION_KINDS = ("text", "number", "choice", "genes", "date")


@dataclass(frozen=True)
class Option:
    """A keyword ``read`` takes, so the Import screen can draw it: text, a number (always passed
    as a float: a route that feeds it to a whole-number key converts it), one of ``choices``,
    genes (a comma list, passed as a list or None) or a date (the screen's date widget, or its
    day widget for a relative file, passed as ``date`` or ``day``; so a date option is named
    ``date``, and the route's ``read`` takes both ``date`` and ``day`` keywords, or a relative
    file's import hits a TypeError). An option left empty is not passed, except genes, which is
    passed as None. No other option may be named ``date``, ``day`` or ``month`` (the date
    widgets' keywords), nor ``data``, ``file`` or ``filename`` (``read`` takes those already)."""
    name: str
    label: str
    kind: str = "text"
    choices: tuple = ()
    help: str = ""

    def __post_init__(self):
        if self.kind not in OPTION_KINDS:
            raise ValueError(f"option kind: {self.kind!r} is not one of {', '.join(OPTION_KINDS)}")
        if (self.kind == "choice") != bool(self.choices):
            raise ValueError("option choices: a choice option needs them, no other kind takes them")
        if self.kind == "date" and self.name != "date":
            raise ValueError(f"option name: a date option is named 'date', not {self.name!r}: "
                             "the Import screen passes it as date or day")
        if self.kind != "date" and self.name in ("date", "day", "month"):
            raise ValueError(f"option name: {self.name!r} belongs to the date widgets; give this "
                             "option another name, or the kind date")
        if self.name in ("data", "file", "filename"):
            raise ValueError(f"option name: {self.name!r} is passed to read already")


@dataclass(frozen=True)
class Adapter:
    key: str
    title: str
    accepts: Callable[[str, bytes], bool]  # (file name, first 4096 bytes)
    read: Callable[..., Result]
    example: bytes | None = None           # a synthetic sample, for "try an example"
    example_name: str = ""
    status: str = IMPLEMENTED
    needs: str = ""                        # the optional package it needs, if any
    about: str = ""
    options: tuple = ()                    # Option rows the Import screen draws for read()


ADAPTERS: dict[str, Adapter] = {}


def register(adapter: Adapter) -> Adapter:
    ADAPTERS[adapter.key] = adapter
    return adapter


def load_all() -> dict[str, Adapter]:
    """Import every route in ``ROUTES`` and return their adapters in that order."""
    for name in ROUTES:
        importlib.import_module(f"{__name__}.{name}")
    return {key: ADAPTERS[key] for key in ROUTES}


def detect(filename: str, data: bytes) -> list[str]:
    """The routes that say they can read this file, in ``ROUTES`` order."""
    adapters, head, out = load_all(), bytes(data[:4096]), []
    for key in ROUTES:
        try:
            if key in adapters and adapters[key].accepts(filename, head):
                out.append(key)
        except Exception:  # noqa: BLE001  a route's guess must never break the import dialog
            continue
    return out


def refused(what: str, reason: str) -> Result:
    """A ``Result`` that accepted nothing."""
    return Result(rejected=[Rejected(what or "file", reason)])


def check_size(data: bytes, limit: int = MAX_BYTES, what: str = "file") -> None:
    """Raise ValueError unless ``data`` is the bytes of a file that is not empty or too large."""
    if not isinstance(data, (bytes, bytearray, memoryview)):
        raise ValueError(f"the {what} must be given as bytes, not {type(data).__name__}")
    if not data:
        raise ValueError(f"the {what} is empty")
    if len(data) > limit:
        raise ValueError(f"the {what} is too large ({len(data) / 1e6:.1f} MB; the limit is "
                         f"{limit / 1e6:.0f} MB)")


def decode(data: bytes) -> str:
    """Text from bytes: UTF-8 with or without a byte-order mark, else Latin-1."""
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data.decode("latin-1")


def parse_json(data: bytes, what: str = "file"):
    """The JSON value in ``data``. Raises ValueError with the reason for an empty or oversized
    input, for text that is not JSON, and for JSON nested too deeply to read."""
    check_size(data, what=what)
    try:
        return json.loads(decode(data))
    except RecursionError:
        raise ValueError(f"the {what} is nested too deeply to read") from None
    except ValueError as err:  # includes json.JSONDecodeError
        raise ValueError(f"the {what} is not valid JSON ({err})") from None


def parse_date(text) -> str | None:
    """``2026-03-14`` from ``2026-03-14`` or ``2026-03-14T10:00:00Z``; None for anything else."""
    head = str(text or "").strip()[:10]
    rest = str(text or "").strip()[10:]
    if len(head) != 10 or (rest and rest[0] not in "T "):
        return None
    try:
        return date.fromisoformat(head).isoformat() if head[4] == head[7] == "-" else None
    except ValueError:
        return None


def resolve_when(file: PatientFile | None, *, date=None, day=None, month=None) -> str | None:
    """The ISO date an entry gets, by the kit's dates rule. A calendar date goes to a calendar
    file; a day or month offset needs a file with an anchor (every relative file has one).
    Raises ValueError with the reason a row is refused; returns None when no time is given."""
    blank = (None, "")
    if date not in blank:
        if file is not None and file.dates == "relative":
            raise ValueError("this file counts days from a start point: give a day or a month, "
                             "not a calendar date")
        iso = parse_date(date)
        if iso is None:  # quote only the start of a bad value: a reason must stay short
            raise ValueError(f"{str(date)[:40]!r} is not a date like 2026-03-14")
        return iso
    if day in blank and month in blank:
        return None
    if file is None or file.anchor is None:
        raise ValueError("a day or month offset needs a file with an anchor date: give a "
                         "calendar date instead")
    offset = str(day if day not in blank else month)[:40]
    try:
        days = float(day) if day not in blank else float(month) * DAYS_PER_MONTH
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{offset!r} is not a finite number") from None
    if not math.isfinite(days):
        raise ValueError(f"{offset!r} is not a finite number")
    try:
        return from_offset(file, days)
    except OverflowError:
        raise ValueError(f"{offset!r} is too far from the file's start point for a "
                         "date") from None


def _extension(data: bytes) -> str:
    for magic, ext in ((b"%PDF", ".pdf"), (b"\x89PNG", ".png"), (b"\xff\xd8\xff", ".jpg")):
        if data.startswith(magic):
            return ext
    return ""


def ingest(file: PatientFile, result: Result, event: str, author: str = "", store=None,
           now: str | None = None) -> tuple[PatientFile, list[Rejected]]:
    """``result`` added to ``file`` as one version. Returns the new file and the entries refused
    as "already in the file". An entry's blob is named by the path it would be stored at, so a
    repeated image is found with or without a store; it is stored, when a ``store`` is given, only
    for an entry that is kept. The file comes back unchanged when nothing new is left."""
    def key(e):
        return (e.kind, e.date, e.end_date, e.name, e.result, e.details)

    seen = [key(e) for e in file.active]
    fresh, duplicates = [], []
    for e in result.entries:
        details = jsonable(e.details, "details")
        token = details.get("attachment")
        data = None
        if isinstance(token, str) and token.startswith("blob:"):
            data = result.blobs.get(token)
            details["attachment"] = (None if data is None else
                                     attachment_path(file.id, "file" + _extension(data), data))
        e = replace(e, details=details)
        if key(e) in seen:
            duplicates.append(Rejected(e.name or e.kind, ALREADY))
            continue
        seen.append(key(e))
        if data is not None:  # kept: store the blob, or say nothing was stored
            e = replace(e, details={**details, "attachment": (
                store.attach(file.id, "file" + _extension(data), data)
                if store is not None else None)})
        fresh.append(e)
    current = file.profile
    patch = {k: v for k, v in result.profile.items() if current.get(k) != v}
    if not fresh and not patch:
        return file, duplicates
    return add_version(file, fresh, event, author, profile=patch, now=now), duplicates
