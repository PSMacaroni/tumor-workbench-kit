import json
import re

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
    return Entry(kind="lab", name="CEA", result=f"{value} ng/mL", date=day, workbench="labs",
                 details={"analyte": "CEA", "value": value, "unit": "ng/mL"})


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


def test_the_cancer_name_is_read_the_way_new_file_writes_it():
    d = started().to_dict()
    assert PatientFile.from_dict({**d, "cancer": " Breast "}).cancer == "breast"
    for empty in ("", "   "):
        with pytest.raises(ValueError, match="cancer"):
            PatientFile.from_dict({**d, "cancer": empty})
    with pytest.raises(ValueError, match="cancer"):
        new_file("P-1", "x", " ")


def test_a_file_whose_versions_contradict_themselves_is_refused():
    f = add_version(started(), [lab("2026-01-05", 3.6)], "v", now=NOW)
    f = add_version(f, withdraw=["e0001"], event="wrong", now=NOW)
    good = f.to_dict()

    def broken(**version):  # the file with its version 3 changed
        d = json.loads(json.dumps(good))
        d["versions"][2].update(version)
        return d

    for d, reason in ((broken(entry_ids=["e0001"]), "adds 'e0001', which version 2 added"),
                      (broken(withdrawn=["e0001", "e0001"]), "already withdrawn"),
                      (broken(created="yesterday"), "created"),
                      (broken(created=5), "created")):
        with pytest.raises(ValueError, match=re.escape(reason)):
            PatientFile.from_dict(d)
    early = json.loads(json.dumps(good))
    early["versions"][0]["withdrawn"] = ["e0001"]  # before version 2 adds it
    with pytest.raises(ValueError, match="not added yet"):
        PatientFile.from_dict(early)
    with pytest.raises(ValueError, match="twice"):
        add_version(add_version(started(), [lab("2026-01-05", 3.6)], "v", now=NOW),
                    withdraw=["e0001", "e0001"], event="twice")


def test_details_come_back_as_plain_json():
    e = Entry(kind="event", name="CEA", details={"values": (1, 2), "nested": {"ok": True}})
    f = add_version(started(), [e], "v", now=NOW)
    assert f.entries[0].details == {"values": [1, 2], "nested": {"ok": True}}
    with pytest.raises(ValueError, match="details"):
        add_version(started(), [Entry(kind="event", name="CEA", details={"when": object()})],
                    "v")


GOOD_LAB = {"analyte": "CEA", "value": 3.6, "unit": "ng/mL", "low": None, "high": 3.0}
VARIANT = {"gene": "PIK3CA", "change": "p.H1047R", "vaf": 0.3}
FACT = {"name": "Grade", "value": "2", "sentence": "Nottingham grade 2."}
READ = {"status": "progression", "new_sites": [], "set_aside": []}
BAD_DETAILS = [  # (kind, details, the key the refusal names)
    ("lab", {**GOOD_LAB, "value": None}, "details.value"),
    ("lab", {k: v for k, v in GOOD_LAB.items() if k != "value"}, "details.value"),
    ("lab", {**GOOD_LAB, "value": "3.6"}, "details.value"),
    ("lab", {**GOOD_LAB, "value": True}, "details.value"),
    ("lab", {**GOOD_LAB, "value": float("inf")}, "details.value"),
    ("lab", {**GOOD_LAB, "analyte": 5}, "details.analyte"),
    ("lab", {**GOOD_LAB, "unit": None}, "details.unit"),
    ("lab", {**GOOD_LAB, "low": "3"}, "details.low"),
    ("lab", {**GOOD_LAB, "high": float("nan")}, "details.high"),
    ("sequencing", {"variants": "PIK3CA p.H1047R"}, "details.variants"),
    ("sequencing", {}, "details.variants"),
    ("sequencing", {"variants": ["PIK3CA"]}, "details.variants[0]"),
    ("sequencing", {"variants": [{**VARIANT, "gene": None}]}, "details.variants[0].gene"),
    ("sequencing", {"variants": [{"gene": "PIK3CA"}]}, "details.variants[0].change"),
    ("sequencing", {"variants": [{**VARIANT, "vaf": 1.5}]}, "details.variants[0].vaf"),
    ("sequencing", {"variants": [{**VARIANT, "vaf": "0.3"}]}, "details.variants[0].vaf"),
    ("document", {"facts": {"Grade": "2"}}, "details.facts"),
    ("document", {"facts": [{"name": "Grade", "sentence": "x"}]}, "details.facts[0].value"),
    ("pathology", {"facts": [{**FACT, "sentence": None}]}, "details.facts[0].sentence"),
    ("pathology", {"facts": [FACT], "text": ["a", "b"]}, "details.text"),
    ("imaging", {"read": "progression"}, "details.read"),
    ("imaging", {"read": {**READ, "status": 3}}, "details.read.status"),
    ("imaging", {"read": {**READ, "new_sites": "bone"}}, "details.read.new_sites"),
    ("imaging", {"read": {**READ, "set_aside": None}}, "details.read.set_aside"),
]


@pytest.mark.parametrize("kind, details, key", BAD_DETAILS)
def test_details_the_workbenches_read_are_checked_by_kind(kind, details, key):
    e = Entry(kind=kind, name="x", details=details)
    with pytest.raises(ValueError, match=re.escape(key + ":")):
        add_version(started(), [e], "v", now=NOW)
    good = add_version(started(), [Entry(kind="event", name="x")], "v", now=NOW).to_dict()
    good["entries"][0].update(kind=kind, details=details)
    with pytest.raises(ValueError, match=re.escape(f"entries[0].{key}:")):
        PatientFile.from_dict(json.loads(json.dumps(good)))


def test_details_that_fit_the_contract_are_accepted():
    for kind, details in (("lab", GOOD_LAB), ("lab", {**GOOD_LAB, "value": 4, "low": 1}),
                          ("sequencing", {"variants": [VARIANT, {**VARIANT, "vaf": None}]}),
                          ("sequencing", {"variants": []}), ("document", {}),
                          ("pathology", {"facts": [FACT], "text": "Nottingham grade 2."}),
                          ("imaging", {}), ("imaging", {"read": None}), ("imaging", {"read": READ}),
                          ("treatment", {}), ("procedure", {}), ("event", {}), ("record", {})):
        add_version(started(), [Entry(kind=kind, name="x", details=details)], "v", now=NOW)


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
    key = "labs:CEA:rise:EGTM breast"
    assert Alert(what="w", evidence=OBSERVED, rule="r", key=key).key == key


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


def test_lesions_event_types_and_treatment_lines_are_checked_when_given():
    lesion = {"id": "L1", "site": "liver", "role": "target", "node": False, "mm": 24.0}
    good = [
        Entry(kind="imaging", name="CT", date="2026-02-01", details={"lesions": [lesion]}),
        Entry(kind="imaging", name="CT", date="2026-02-01", details={}),          # older files
        Entry(kind="imaging", name="CT", date="2026-02-01",
              details={"lesions": [{"id": "N1", "role": "target", "node": True, "mm": None,
                                    "state": "not evaluable"}]}),
        Entry(kind="treatment", name="Synthetic regimen", date="2026-01-10",
              details={"drugs": ["drug a", "drug b"], "line": 1, "stopped_for": "progression"}),
        Entry(kind="treatment", name="Synthetic regimen", date="2026-01-10", details={}),
        Entry(kind="event", name="Death", date="2026-09-01", details={"type": "death"}),
        Entry(kind="event", name="Clinic visit", date="2026-03-01", details={"note": "x"}),
    ]
    f = add_version(started(), good, "v", now=NOW)
    assert PatientFile.from_dict(f.to_dict()) == f
    bad = [
        ("imaging", {"lesions": "L1"}), ("imaging", {"lesions": [{**lesion, "role": "main"}]}),
        ("imaging", {"lesions": [{**lesion, "mm": -1}]}),
        ("imaging", {"lesions": [{**lesion, "mm": float("nan")}]}),
        ("imaging", {"lesions": [{**lesion, "id": ""}]}),
        ("imaging", {"lesions": [{**lesion, "node": "yes"}]}),
        ("treatment", {"drugs": "drug a"}), ("treatment", {"drugs": [1]}),
        ("treatment", {"line": 0}), ("treatment", {"line": True}), ("treatment", {"line": 1.5}),
        ("treatment", {"stopped_for": "bored"}), ("event", {"type": "birthday"}),
    ]
    for kind, details in bad:
        with pytest.raises(ValueError, match="details"):
            add_version(started(), [Entry(kind=kind, name="x", details=details)], "v", now=NOW)


def test_an_evidence_entry_needs_its_source_ref_and_statement():
    good = {"source": "CIViC", "ref": "EID1", "statement": "Synthetic statement.",
            "about": {"gene": "BRAF"}}
    f = add_version(started(), [Entry(kind="evidence", name="Synthetic evidence", details=good)],
                    "evidence", now=NOW)
    assert f.entries[0].date is None and PatientFile.from_dict(f.to_dict()) == f
    for bad in ({**good, "ref": ""}, {**good, "statement": 3}, {**good, "about": {"gene": 1}},
                {**good, "url": 5}, {**good, "about": "BRAF"}):
        with pytest.raises(ValueError, match="details"):
            add_version(started(), [Entry(kind="evidence", name="x", details=bad)], "e", now=NOW)
