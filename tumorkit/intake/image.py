"""Images: a PNG or JPEG kept as an attachment, its entry queued until a reader exists.

The image is stored as it arrives, with whatever it shows and whatever metadata it carries.
"""

from __future__ import annotations

import os

from tumorkit.intake import Adapter, Result, check_size, refused, register, resolve_when
from tumorkit.model import QUEUED, Entry

MAGIC = (b"\x89PNG\r\n\x1a\n", b"\xff\xd8\xff")
# what -> (entry kind, workbench)
WHAT = {"slide region": ("pathology", "documents"), "scan": ("imaging", "imaging"),
        "photo of a report": ("document", "documents")}
REASON = "needs a reader"


def read(data, *, filename="", file=None, date=None, day=None, month=None,
         what="slide region") -> Result:
    """One queued entry holding the image as ``blob:0``."""
    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    if not data.startswith(MAGIC):
        return refused(filename, "not a PNG or JPEG image")
    if what not in WHAT:
        return refused(filename, f"what: {str(what)[:40]!r} is not one of {', '.join(WHAT)}")
    try:
        when = resolve_when(file, date=date, day=day, month=month)
    except ValueError as err:
        return refused(filename, str(err))
    kind, workbench = WHAT[what]
    if kind == "imaging":
        details = {"modality": None, "body_part": None, "description": None, "text": None,
                   "read": None, "header": None}
    else:
        details = {"doc_type": what, "text": "", "facts": [], "pages": None}
    details.update(attachment="blob:0", queued_reason=REASON)
    entry = Entry(kind=kind, name=what.capitalize(), result=f"queued: {REASON}", date=when,
                  workbench=workbench, status=QUEUED,
                  source=f"image: {os.path.basename(filename)}" if filename else "image",
                  details=details)
    return Result(entries=[entry], blobs={"blob:0": bytes(data)})


ADAPTER = register(Adapter(
    "image", "Image", lambda name, head: head.startswith(MAGIC), read,
    about="A PNG or JPEG (a slide region, a scan, a photo of a report), stored and queued for "
          "a reader."))
