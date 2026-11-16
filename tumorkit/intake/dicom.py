"""DICOM: an imaging entry from a few technical header fields.

Only the keywords in ``TAGS`` are read, and pixels are not. A name, an identifier or a birth date
in the header never enters the file, and the DICOM file itself is never stored. The file's name
is left out of ``Entry.source`` too, because DICOM exports are often named after the patient.
"""

from __future__ import annotations

import io
import math
from collections.abc import Sequence

from tumorkit.intake import (
    Adapter,
    Result,
    check_size,
    parse_date,
    refused,
    register,
    resolve_when,
)
from tumorkit.model import Entry

TAGS = ("Modality", "StudyDate", "StudyDescription", "SeriesDescription", "BodyPartExamined",
        "Rows", "Columns", "NumberOfFrames", "SliceThickness", "PixelSpacing", "Manufacturer")
WHAT = "DICOM file"  # refusals never echo the file's name
_MAX_VALUES = 16


def _scalar(value):
    """A str, int or finite float as the built-in type (pydicom's DS and IS subclass them)."""
    if isinstance(value, str):
        return str(value)
    if isinstance(value, int) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, float) and math.isfinite(value):
        return float(value)
    return None


def _plain(value):
    """A header value as JSON types: a scalar or a short list of scalars (PixelSpacing); None
    for anything else, which is dropped (a bytes value is never turned into a list of ints)."""
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        items = [_scalar(v) for v in value][:_MAX_VALUES + 1]
        ok = 0 < len(items) <= _MAX_VALUES and None not in items
        return items if ok else None
    return _scalar(value)


def read(data, *, filename="", file=None, day=None, month=None) -> Result:
    """One imaging entry dated by ``StudyDate``; a relative file needs ``day`` or ``month``."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(WHAT, str(err))
    try:
        import pydicom
    except ImportError:
        return refused(WHAT, "reading DICOM headers needs the pydicom package "
                             "(pip install pydicom)")
    try:
        ds = pydicom.dcmread(io.BytesIO(data), stop_before_pixels=True, specific_tags=list(TAGS))
        header = {k: _plain(ds.get(k)) for k in TAGS}
    except Exception as err:  # pydicom raises many kinds on a broken or foreign file
        return refused(WHAT, f"not a readable DICOM file ({type(err).__name__})")
    header = {k: v for k, v in header.items() if v not in (None, "")}
    if not header:  # pydicom stops quietly at the end of a truncated file
        return refused(WHAT, "none of the listed header fields could be read (a truncated "
                             "file, or not an image)")
    relative = file is not None and file.dates == "relative"
    notes, study = [], str(header.pop("StudyDate", ""))
    iso = parse_date(f"{study[:4]}-{study[4:6]}-{study[6:]}") if len(study) == 8 else None
    try:
        if day not in (None, "") or month not in (None, ""):
            when = resolve_when(file, day=day, month=month)
        elif relative:
            raise ValueError("this file counts days from a start point: give a day or a month "
                             "for the study")
        else:
            if study and iso is None:
                notes.append("the study date could not be read, so the entry has no date")
            when = resolve_when(file, date=iso)
    except ValueError as err:
        return refused(WHAT, str(err))
    if iso and not relative:  # a relative file never keeps a calendar date
        header["StudyDate"] = iso
    modality = header.get("Modality")
    description = header.get("StudyDescription") or header.get("SeriesDescription")
    size = ""
    if "Rows" in header and "Columns" in header:
        size = f"{header['Rows']} x {header['Columns']} pixels"
    return Result(notes=notes, entries=[Entry(
        kind="imaging", name=description or f"{modality or 'DICOM'} study",
        result=", ".join(str(x) for x in (modality, header.get("BodyPartExamined"), size) if x),
        date=when, workbench="imaging", source="DICOM header",
        details={"modality": modality, "body_part": header.get("BodyPartExamined"),
                 "description": description, "text": None, "read": None, "header": header,
                 "attachment": None})])


def _accepts(name: str, head: bytes) -> bool:
    return name.lower().endswith(".dcm") or head[128:132] == b"DICM"


ADAPTER = register(Adapter(
    "dicom", "DICOM header", _accepts, read, needs="pydicom",
    about="The listed technical header fields of one DICOM file; never a name, an id, a birth "
          "date or pixels, and the file is not stored."))
