"""A report or note as text or PDF: one document entry with its text, the facts the rules find
(``facts``, each with the offsets of its sentence in ``text``), the matches a negation or a hedge
set aside (``set_aside``) and the rule set's version (``rules``). A PDF needs ``pypdf``. A PDF
without a text layer (a scan) is read by ``ocr`` when one is given; otherwise it is kept as an
attachment and queued for a reader. Adapted from MuFFLe++ ``read_text``, ``document_test`` and
``scanned_test``.
"""

from __future__ import annotations

import io
import itertools
import os

from tumorkit.intake import (
    Adapter,
    Result,
    check_size,
    decode,
    facts,
    refused,
    register,
    resolve_when,
)
from tumorkit.model import IMPLEMENTED, QUEUED, Entry

KEY = "document"
MAX_CHARS = 200_000
MAX_PAGES = 200
NO_TEXT = "no text layer; needs a reader"
EXAMPLE = b"""Synthetic example, written by hand; not a real patient's report.

SURGICAL PATHOLOGY REPORT
Specimen: left breast, core needle biopsy.
Diagnosis: invasive ductal carcinoma, Nottingham grade 2 (tubules 3, nuclei 2, mitoses 1).
Tumor size: 1.8 cm.
Lymphovascular invasion: not identified.
Estrogen receptor: positive (90%, Allred 8). Progesterone receptor: positive (40%).
HER2: negative (IHC 1+).
Ki-67: 15%.
"""


def text_of(data: bytes, filename: str = "") -> tuple[str, int | None]:
    """(text, pages): a PDF's text layer ("" for a scan) and its page count, or a text file's
    text and None. Raises ValueError with the reason the file cannot be read."""
    check_size(data)
    if filename.lower().endswith(".pdf") or data[:5] == b"%PDF-":
        try:
            from pypdf import PdfReader
        except ImportError:
            raise ValueError("reading a PDF needs the pypdf package (pip install pypdf)") from None
        try:
            reader = PdfReader(io.BytesIO(data))
            encrypted = reader.is_encrypted
            pages = len(reader.pages)
            text = "" if encrypted else "\n".join(
                p.extract_text() or "" for p in itertools.islice(reader.pages, MAX_PAGES))
        except Exception as err:  # pypdf raises many kinds of error on a broken file
            raise ValueError(f"the PDF could not be read ({err})") from None
        if encrypted:
            raise ValueError("the PDF is encrypted; export it without a password")
        text = text.strip()
    else:
        if b"\x00" in data[:4096]:
            raise ValueError("not a text file or a PDF")
        text, pages = decode(data).strip(), None
        if not text:
            raise ValueError("the document is empty")
    return check_chars(text), pages


def check_chars(text: str) -> str:
    """``text``, or ValueError when it is longer than ``MAX_CHARS``."""
    if len(text) > MAX_CHARS:
        raise ValueError(f"the document has {len(text):,} characters; the limit is {MAX_CHARS:,}")
    return text


def pages_note(pages: int | None) -> list[str]:
    """The note for a PDF longer than ``MAX_PAGES``, which is read only that far."""
    if pages and pages > MAX_PAGES:
        return [f"the PDF has {pages} pages; only the first {MAX_PAGES} were read"]
    return []


def read(data, *, filename="", file=None, date=None, day=None, month=None, doc_type="report",
         title="", cancer=None, ocr=None) -> Result:
    """One document entry, or the reason the file is refused. ``cancer`` picks the fact rules;
    without it, the file's cancer. ``ocr(data) -> str`` reads a PDF that has no text layer."""
    try:
        when = resolve_when(file, date=date, day=day, month=month)
        text, pages = text_of(data, filename)
        if not text and ocr is not None:
            try:
                text = str(ocr(data) or "").strip()
            except Exception as err:  # someone else's reader: its failure is a refusal
                raise ValueError(f"the reader failed ({err})") from None
            if not text:
                raise ValueError("the reader returned no text")
            check_chars(text)
    except ValueError as err:
        return refused(filename, str(err))
    base = os.path.basename(filename)
    if cancer is None and file is not None:
        cancer = file.cancer
    found, aside = facts.read(text, cancer)
    queued = not text
    line = "; ".join(f"{f['name']}: {f['value']}" for f in found)
    result = "queued: " + NO_TEXT if queued else line or "no fact found by the rules"
    entry = Entry(
        kind="pathology" if doc_type == "pathology report" else "document",
        name=title or base or doc_type, result=result, date=when, workbench="documents",
        status=QUEUED if queued else IMPLEMENTED, source=f"{KEY}: {base}" if base else KEY,
        details={"doc_type": doc_type, "text": text, "facts": found, "set_aside": aside,
                 "rules": facts.RULES_VERSION, "pages": pages,
                 "attachment": "blob:0" if queued else None,
                 "queued_reason": NO_TEXT if queued else ""})
    return Result(entries=[entry], blobs={"blob:0": data} if queued else {},
                  notes=pages_note(pages))


def _accepts(filename: str, head: bytes) -> bool:
    return filename.lower().endswith((".pdf", ".txt", ".md")) or head.startswith(b"%PDF-")


ADAPTER = register(Adapter(
    KEY, "Report or note (text or PDF)", _accepts, read, example=EXAMPLE,
    example_name="pathology.txt", needs="pypdf",
    about="the text and the facts the rules find, each with its sentence; a scanned PDF is kept "
          "and queued for a reader (pypdf reads PDFs)"))
