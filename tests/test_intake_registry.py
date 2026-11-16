import codecs

import pytest

from tumorkit import intake
from tumorkit.intake import (
    MAX_BYTES,
    Adapter,
    Rejected,
    Result,
    check_size,
    decode,
    ingest,
    parse_date,
    refused,
    resolve_when,
)
from tumorkit.intake.labs_reference import lab_entry
from tumorkit.model import QUEUED, Entry, new_file
from tumorkit.store import Store


def test_ingest_adds_a_version_and_refuses_what_is_already_there(tmp_path):
    s = Store(tmp_path)
    f = s.new("First", "breast")
    r = Result(entries=[lab_entry("CEA", 3.6, "ng/mL", date="2026-01-05", source="typed")],
               profile={"stage": "II"})
    g, dup = ingest(f, r, "one value")
    assert len(g.active) == 1 and g.profile["stage"] == "II" and dup == []
    h, dup = ingest(g, r, "again")
    assert h == g and dup[0].reason == "already in the file"


def test_ingest_stores_blobs(tmp_path):
    s = Store(tmp_path)
    f = s.new("First", "breast")
    e = Entry(kind="document", name="scan", status=QUEUED, details={"attachment": "blob:0"})
    g, _ = ingest(f, Result(entries=[e], blobs={"blob:0": b"%PDF-1.7 abc"}), "scan", store=s)
    rel = g.active[0].details["attachment"]
    assert rel.endswith(".pdf") and s.attachment(rel) == b"%PDF-1.7 abc"
    h, _ = ingest(f, Result(entries=[e], blobs={"blob:0": b"abc"}), "scan")  # no store: not kept
    assert h.active[0].details["attachment"] is None


PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 64


def test_the_same_image_twice_is_already_in_the_file_and_writes_nothing(tmp_path):
    from tumorkit.intake import image
    from tumorkit.store import attachment_path

    s = Store(tmp_path)
    f = s.new("First", "breast")
    once, _ = ingest(f, image.read(PNG, filename="a.png", date="2026-01-05"), "image", store=s)
    rel = once.active[0].details["attachment"]
    assert rel == attachment_path(f.id, "file.png", PNG) and s.attachment(rel) == PNG
    again = image.read(PNG, filename="b.png", date="2026-01-05")
    preview, dup = ingest(once, again, "preview")  # a dry run, as the app's preview
    assert preview is once and [d.reason for d in dup] == ["already in the file"]
    (tmp_path / rel).unlink()
    saved, dup = ingest(once, again, "image again", store=s)
    assert saved is once and [d.reason for d in dup] == ["already in the file"]
    assert not (tmp_path / rel).exists()  # the refused duplicate wrote nothing


def test_resolve_when_follows_the_dates_rule():
    cal = new_file("P-1", "c", "breast")
    rel = new_file("T-1", "r", "breast", dates="relative")
    anchored = new_file("P-2", "c", "breast", anchor="2026-01-01")
    assert resolve_when(cal, date="2026-03-14") == "2026-03-14"
    assert resolve_when(rel, month=4) == "2000-05-02"  # 4 * 30.4375 = 121.75, so 122 days
    assert resolve_when(rel, day="120") == "2000-04-30"
    assert resolve_when(anchored, day=10) == "2026-01-11"
    assert resolve_when(cal) is None
    assert resolve_when(None, date="2026-03-14T10:00:00Z") == "2026-03-14"
    for file, kw in ((cal, {"day": 120}), (rel, {"date": "2026-03-14"}), (None, {"month": 2}),
                     (cal, {"date": "14/03/2026"}), (rel, {"day": "soon"})):
        with pytest.raises(ValueError):
            resolve_when(file, **kw)
    for file, kw in ((cal, {"date": "x" * 5000}), (rel, {"day": "y" * 5000})):
        with pytest.raises(ValueError) as refusal:  # a bad value is quoted, never in full
            resolve_when(file, **kw)
        assert len(str(refusal.value)) < 120
    # an offset that is not finite, or too far from the start point for a date, is refused
    for value in ("1e9", "99999999", "-1e6", "inf", "-inf", "nan", 10**400, float("nan")):
        for kw in ({"day": value}, {"month": value}):
            with pytest.raises(ValueError) as refusal:
                resolve_when(rel, **kw)
            reason = str(refusal.value)
            assert len(reason) < 120 and ("finite" in reason or "too far" in reason), reason


def test_helpers_at_the_boundary():
    assert parse_date(" 2026-03-14 ") == "2026-03-14" and parse_date("2026-02-30") is None
    assert parse_date("March 2026") is None and parse_date("") is None
    assert decode(codecs.BOM_UTF8 + b"a;b") == "a;b" and decode(b"caf\xe9") == "caf\xe9"
    with pytest.raises(ValueError, match="empty"):
        check_size(b"")
    with pytest.raises(ValueError, match="too large"):
        check_size(b"a" * (MAX_BYTES + 1))
    for not_bytes in ("text", 5, None, ["a"]):
        with pytest.raises(ValueError):
            check_size(not_bytes)
    r = refused("labs.csv", "no value column")
    assert r.entries == [] and r.rejected == [Rejected("labs.csv", "no value column")]


def test_parse_json_refuses_what_it_cannot_read():
    assert intake.parse_json(b'{"a": [1, 2]}') == {"a": [1, 2]}
    for bad in (b"", b"{not json", b"[" * 100_000 + b"]" * 100_000):
        with pytest.raises(ValueError):
            intake.parse_json(bad)


def test_an_adapter_declares_its_options():
    from tumorkit.intake import Option
    assert intake.load_all()["labs_csv"].options == ()  # adapters without options as before
    o = Option("purity", "Tumor purity", "number", help="a fraction")
    assert (o.kind, o.choices, Option("site", "Site").kind) == ("number", (), "text")
    a = Adapter("fake", "Fake", lambda n, h: False, lambda d, **k: Result(), options=(o,))
    assert a.options == (o,)
    for bad in ({"kind": "slider"}, {"kind": "choice"}, {"kind": "text", "choices": ("a",)}):
        with pytest.raises(ValueError, match="option"):
            Option("x", "X", **bad)
    assert Option("date", "When", "date").name == "date"
    for name in ("day", "month", "collected"):  # the page passes a date option as date or day
        with pytest.raises(ValueError, match="option name: a date option is named 'date'"):
            Option(name, "When", "date")
    for name in ("date", "day", "month"):  # the date widgets' names: only a date option
        for kind in ("text", "number", "genes"):
            with pytest.raises(ValueError, match="option name"):
                Option(name, "When", kind)
    for name in ("file", "filename"):  # read() takes these already: passed twice, TypeError
        for kind in ("text", "number", "genes"):
            with pytest.raises(ValueError, match="passed to read already"):
                Option(name, "X", kind)


def _draw_declared_options():
    """An Import-screen script (run by AppTest): two synthetic adapters' declared options."""
    from types import SimpleNamespace

    import streamlit as st

    from app.views import imports
    from tumorkit import intake
    from tumorkit.intake import Adapter, Option, Result

    def fake(key, *options):
        intake.register(Adapter(key, "Fake", lambda n, h: False, lambda d, **k: Result(),
                                options=options))

    fake("fake_opts", Option("sample_type", "Sample type", "choice", ("tissue", "plasma")),
         Option("purity", "Purity", "number"), Option("site", "Site"),
         Option("tracked", "Tracked genes", "genes"), Option("date", "Date", "date"))
    fake("fake_rel", Option("date", "Date", "date"))
    fake("fake_none")
    st.session_state["calendar"] = imports._options("fake_opts", SimpleNamespace(dates="calendar"))
    st.session_state["relative"] = imports._options("fake_rel", SimpleNamespace(dates="relative"))
    st.session_state["none"] = imports._options("fake_none", SimpleNamespace(dates="calendar"))


def test_the_import_screen_draws_the_options_an_adapter_declares(monkeypatch):
    pytest.importorskip("streamlit")
    from datetime import date

    from streamlit.testing.v1 import AppTest

    monkeypatch.setattr(intake, "ADAPTERS", dict(intake.ADAPTERS))  # keep the registry clean
    at = AppTest.from_function(_draw_declared_options, default_timeout=60).run()
    assert not at.exception
    assert at.session_state["calendar"] == {"tracked": None}  # empty options are not passed
    assert at.session_state["relative"] == {} and at.session_state["none"] == {}
    at.selectbox(key="opt-fake_opts-sample_type").select("plasma")
    at.number_input(key="opt-fake_opts-purity").set_value(0.45)
    at.text_input(key="opt-fake_opts-site").input(" breast ")
    at.text_input(key="opt-fake_opts-tracked").input("ESR1, PIK3CA ,")
    at.date_input(key="opt-fake_opts-date").set_value(date(2026, 3, 14))
    at.text_input(key="opt-fake_rel-day").input("120")
    at.run()
    assert not at.exception
    assert at.session_state["calendar"] == {"date": "2026-03-14", "sample_type": "plasma",
                                            "purity": 0.45, "site": "breast",
                                            "tracked": ["ESR1", "PIK3CA"]}
    assert at.session_state["relative"] == {"day": "120"}


def test_register_and_detect(monkeypatch):
    monkeypatch.setattr(intake, "ROUTES", ("fake",))
    monkeypatch.setattr(intake, "ADAPTERS", {})
    monkeypatch.setattr(intake, "load_all", lambda: intake.ADAPTERS)

    def boom(name, head):
        raise RuntimeError("accepts must never break detect")

    a = intake.register(Adapter("fake", "Fake", lambda name, head: name.endswith(".fake"),
                                lambda d, **k: Result()))
    assert intake.detect("x.fake", b"abc") == ["fake"] and intake.detect("x.csv", b"abc") == []
    monkeypatch.setattr(intake, "ADAPTERS", {"fake": Adapter("fake", "Fake", boom, a.read)})
    assert intake.detect("x.fake", b"abc") == []
