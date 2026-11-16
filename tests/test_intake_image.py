from tumorkit.intake import image, ingest
from tumorkit.model import QUEUED
from tumorkit.store import Store

PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 32   # magic bytes are all the route checks
JPEG = b"\xff\xd8\xff\xe0" + b"\x00" * 32


def test_image_is_queued_with_its_bytes(tmp_path):
    r = image.read(PNG, filename="region.png", date="2026-02-01")
    e = r.entries[0]
    assert (e.kind, e.workbench, e.status, e.date) == ("pathology", "documents", QUEUED,
                                                       "2026-02-01")
    assert e.details["attachment"] == "blob:0" and r.blobs == {"blob:0": PNG}
    assert e.details["queued_reason"] == "needs a reader"
    s = Store(tmp_path)
    g, _ = ingest(s.new("First", "breast"), r, "slide region", store=s)
    assert s.attachment(g.active[0].details["attachment"]) == PNG
    assert image.read(b"Synthetic example, plain text", filename="notes.png").rejected


def test_what_picks_the_kind():
    assert image.read(JPEG, what="scan").entries[0].kind == "imaging"
    e = image.read(JPEG, what="photo of a report").entries[0]
    assert (e.kind, e.workbench) == ("document", "documents")
    assert "what" in image.read(JPEG, what="selfie").rejected[0].reason
    reason = image.read(JPEG, what="s" * 5000).rejected[0].reason
    assert "s" * 40 in reason and "s" * 41 not in reason  # a bad value quoted, never in full
    assert image.ADAPTER.accepts("x", PNG) and not image.ADAPTER.accepts("x.png", b"text")
