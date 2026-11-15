"""DICOM: an imaging entry from a few technical header fields.

Only the keywords in ``TAGS`` are read, and pixels are not. A name, an identifier or a birth date
in the header never enters the file, and the DICOM file itself is never stored. The file's name
is left out of ``Entry.source`` too, because DICOM exports are often named after the patient.
"""

from __future__ import annotations

import io

from tumorkit.intake import Adapter, Result, check_size, refused, register, resolve_when
from tumorkit.model import Entry

TAGS = ("Modality", "StudyDate", "StudyDescription", "SeriesDescription", "BodyPartExamined",
        "Rows", "Columns", "NumberOfFrames", "SliceThickness", "PixelSpacing", "Manufacturer")


def _plain(value):
    """A header value as JSON types (pydicom's DS and IS are float and int subclasses)."""
    for kind in (str, int, float):
        if isinstance(value, kind):
            return kind(value)
    return [_plain(v) for v in value]  # a multi-valued field such as PixelSpacing


def read(data, *, filename="", file=None, day=None, month=None) -> Result:
    """One imaging entry dated by ``StudyDate``; a relative file needs ``day`` or ``month``."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    try:
        import pydicom
    except ImportError:
        return refused(filename, "reading DICOM headers needs the pydicom package "
                                 "(pip install pydicom)")
    try:
        ds = pydicom.dcmread(io.BytesIO(data), stop_before_pixels=True, specific_tags=list(TAGS))
        header = {k: _plain(ds.get(k)) for k in TAGS if ds.get(k) not in (None, "")}
    except Exception as err:  # pydicom raises many kinds on a broken or foreign file
        return refused(filename, f"not a readable DICOM file ({type(err).__name__})")
    offset = day not in (None, "") or month not in (None, "")
    study = str(header.get("StudyDate", ""))
    try:
        if offset:
            when = resolve_when(file, day=day, month=month)
            header.pop("StudyDate", None)  # the offset stands in for the calendar date
        else:
            when = resolve_when(file, date=f"{study[:4]}-{study[4:6]}-{study[6:8]}"
                                if len(study) == 8 else None)
    except ValueError as err:
        return refused(filename, str(err))
    modality = header.get("Modality")
    description = header.get("StudyDescription") or header.get("SeriesDescription")
    size = ""
    if "Rows" in header and "Columns" in header:
        size = f"{header['Rows']} x {header['Columns']} pixels"
    return Result(entries=[Entry(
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
