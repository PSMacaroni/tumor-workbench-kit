import json

import pytest

from tumorkit.model import (
    LITERATURE,
    OBSERVED,
    Alert,
    Entry,
    Finding,
    PatientFile,
    Source,
    add_version,
    day_of,
    from_offset,
    new_file,
    show_date,
)

NOW = "2026-01-01T00:00:00+00:00"


def lab(day, value):
    return Entry(kind="lab", name="CEA", result=f"{value} ng/mL", date=day, workbench="labs")


def started(**kw):
    return new_file("P-0001", "Example", "breast", now=NOW, **kw)


def test_add_version_assigns_ids_and_leaves_the_old_file_alone():
    f0 = started()
    f1 = add_version(f0, [lab("2026-01-05", 3.6), lab("2026-02-05", 4.1)], "two values", now=NOW)
    assert [e.id for e in f1.entries] == ["e0001", "e0002"]
    assert f0.entries == () and f1.latest.n == 2 and f1.latest.entry_ids == ("e0001", "e0002")
    f2 = add_version(f1, [lab("2026-03-05", 4.4)], "third value", now=NOW)
    assert f2.entries[-1].id == "e0003" and f2.version_of("e0003") == 3


def test_withdraw_hides_an_entry_from_then_on_but_keeps_it_in_the_file():
    f = add_version(started(), [lab("2026-01-05", 3.6)], "v", now=NOW)
    g = add_version(f, [lab("2026-01-05", 3.8)], "corrected value", withdraw=["e0001"], now=NOW)
    assert [e.id for e in g.active] == ["e0002"] and len(g.entries) == 2
    assert [e.id for e in g.at(2).active] == ["e0001"]
    with pytest.raises(ValueError):
        add_version(g, withdraw=["e0001"], event="twice")
    with pytest.raises(ValueError):
        g.at(9)


def test_profile_is_the_versions_merged_and_none_removes_a_field():
    f = started(profile={"sex": "female", "stage": "II"})
    g = add_version(f, profile={"stage": "IV", "sex": None}, event="restaged", now=NOW)
    assert g.profile == {"stage": "IV"} and g.at(1).profile == {"sex": "female", "stage": "II"}


def test_round_trip_and_bad_files():
    f = add_version(started(), [lab("2026-01-05", 3.6)], "v", now=NOW)
    assert PatientFile.from_dict(json.loads(json.dumps(f.to_dict()))) == f
    d = f.to_dict()
    del d["cancer"]
    with pytest.raises(ValueError, match="cancer"):
        PatientFile.from_dict(d)
    with pytest.raises(ValueError, match="schema"):
        PatientFile.from_dict({**f.to_dict(), "schema": 2})
    with pytest.raises(ValueError, match="entries"):
        PatientFile.from_dict({**f.to_dict(), "entries": "none"})
    with pytest.raises(ValueError, match="versions"):
        PatientFile.from_dict({**f.to_dict(), "entries": []})  # version 2 names a missing entry
    with pytest.raises(ValueError):
        PatientFile.from_dict("not a file")


def test_details_come_back_as_plain_json():
    e = Entry(kind="lab", name="CEA", details={"values": (1, 2), "nested": {"ok": True}})
    f = add_version(started(), [e], "v", now=NOW)
    assert f.entries[0].details == {"values": [1, 2], "nested": {"ok": True}}
    with pytest.raises(ValueError, match="details"):
        add_version(started(), [Entry(kind="lab", name="CEA", details={"when": object()})], "v")


def test_labels_are_enforced():
    with pytest.raises(ValueError):
        Finding(key="k", text="t", evidence="certain")
    with pytest.raises(ValueError):
        Source("a hunch")
    with pytest.raises(ValueError):
        Alert(what="w", evidence=OBSERVED, rule="r", trust="total")
    a = Alert(what="w", evidence=OBSERVED, rule="r", threshold=Source(LITERATURE, "x"),
              trust="moderate", consequence=3)
    assert a.priority == pytest.approx(1.8)


def test_by_date_orders_by_date_then_by_the_order_added():
    from dataclasses import replace

    from tumorkit.model import by_date, count
    rows = [replace(lab("2026-01-05", 1), id="e10000"), replace(lab("2026-01-05", 2), id="e9999"),
            replace(lab(None, 3), id="e0001"), replace(lab("2025-12-01", 4), id="e0002")]
    assert [e.id for e in by_date(rows)] == ["e0002", "e9999", "e10000", "e0001"]
    assert (count(1, "study", "studies"), count(3, "study", "studies")) == ("1 study", "3 studies")


def test_an_alert_has_an_optional_stable_key():
    assert Alert(what="w", evidence=OBSERVED, rule="r").key == ""
    assert Alert(what="w", evidence=OBSERVED, rule="r", key="labs:CEA:rise").key == "labs:CEA:rise"


def test_relative_files_show_days():
    f = new_file("T-1", "Relative", "Breast ", dates="relative", now=NOW)
    assert f.anchor == "2000-01-01" and f.cancer == "breast"
    assert from_offset(f, 120) == "2000-04-30" and show_date(f, "2000-04-30") == "day 120"
    assert day_of(f, "2000-04-30") == 120 and show_date(f, None) == "no date"
    cal = started()
    assert show_date(cal, "2026-03-14") == "2026-03-14" and day_of(cal, "2026-03-14") is None
    with pytest.raises(ValueError):
        from_offset(cal, 10)


def test_add_version_refuses_bad_input():
    f = started()
    bad = (Entry(kind="xray", name="x"), Entry(kind="lab", name="x", date="05/01/2026"),
           Entry(kind="lab", name=""), Entry(kind="lab", name="x", status="done"),
           Entry(kind="treatment", name="x", date="2026-03-01", end_date="2026-01-01"))
    for e in bad:
        with pytest.raises(ValueError):
            add_version(f, [e], "v")
    with pytest.raises(ValueError):
        add_version(f, event="nothing")
    with pytest.raises(ValueError):
        add_version(f, withdraw=["e9999"], event="v")
    with pytest.raises(ValueError):
        new_file("P-1", "x", "breast", kind="real")
