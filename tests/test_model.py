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


# wave 2 contract: optional sequencing and document keys, and the omics kind (synthetic values)
SEQ = {"sample": "SYN-S1", "assay": "synthetic panel", "panel": None,
       "variants": [{"gene": "PIK3CA", "change": "p.H1047R", "consequence": "missense_variant",
                     "vaf": 0.3, "alt": 30, "depth": 100},
                    {"gene": "TP53", "change": "p.R175H", "vaf": None, "alt": None, "depth": 0}],
       "sample_type": "plasma", "site": "blood", "genome_build": "GRCh38",
       "detection_limit": 0.001, "tracked": [{"gene": "ESR1", "change": "p.D538G"}],
       "purity": 1, "ploidy": 2.1, "tumor_fraction": 0.12, "estimates_source": "synthetic",
       "territory_mb": 1.2, "counts": {"records": 10, "passed": 4, "protein_altering": 2},
       "copy_number": [{"gene": "ERBB2", "copies": 8.5, "call": 2, "chrom": "17", "start": 1},
                       {"gene": "CDKN2A", "copies": None, "call": -2},
                       {"gene": "MYC", "copies": 0}],
       "segments": [{"chrom": "17", "start": 1, "end": 1000, "log2": -0.4, "copies": None},
                    {"chrom": "8", "start": 6, "end": 6, "log2": None, "copies": 3.0}]}
DOC = {"text": "ER positive. HER2 negative.", "rules": "synthetic-1",
       "facts": [{"name": "ER", "value": "positive", "sentence": "ER positive.", "field": "er",
                  "rule": "status", "start": 0, "end": 12},
                 {"name": "HER2", "value": "negative", "sentence": "HER2 negative.",
                  "start": 13, "end": 27}],  # text[start:end] is the sentence, end exclusive
       "set_aside": [{"name": "PR", "value": "positive", "sentence": "No PR positive.",
                      "why": "negated"}]}
OMICS = {"layer": "rna", "scale": "tpm", "values": {"ESR1": 12.5, "ERBB2": 0, "X" * 64: 1},
         "sample": "SYN-R1", "assay": "synthetic RNA-seq", "reference": None, "rejected": 0}


def test_the_wave_2_keys_load_when_good_and_when_absent():
    for fact in DOC["facts"]:
        assert DOC["text"][fact["start"]:fact["end"]] == fact["sentence"]
    goods = [("sequencing", SEQ), ("document", DOC), ("pathology", DOC), ("omics", OMICS),
             ("omics", {**OMICS, "values": {}}),
             ("omics", {"layer": "methylation", "scale": "beta",
                        "values": {"ESR1": 0, "BRCA1": 1}}),
             ("omics", {"layer": "protein", "scale": "z-score", "values": {"AKT": -3.2},
                        "reference": {"name": "synthetic cohort", "n": 40}}),
             ("omics", {**OMICS, "reference": {"name": "synthetic cohort", "n": None}}),
             ("sequencing", {"variants": [], "copy_number": [{"gene": "ERBB2", "call": 2}]}),
             ("sequencing", {**SEQ, "sample_type": ""}),
             ("sequencing", {**SEQ, "panel": ["ESR1", "PIK3CA", "TP53"]}),
             ("sequencing", {**SEQ, "tumor_fraction": 0}),    # the assay estimated none
             ("sequencing", {**SEQ, "tumor_fraction": 1.0}),
             ("sequencing", {**SEQ, "detection_limit": 0.999}),
             ("sequencing", _seg(start=10, end=10)),  # one base: start == end
             ("sequencing", {**SEQ, "detection_limit": None, "purity": None, "ploidy": None,
                             "tumor_fraction": None, "territory_mb": None, "counts": None}),
             ("sequencing", {**SEQ, "counts": {**SEQ["counts"], "filtered": False}})]
    for name in SEQ:  # each optional key absent
        if name != "variants":
            goods.append(("sequencing", _without(SEQ, name)))
    plain = {k: v for k, v in DOC["facts"][0].items() if k not in ("field", "rule", "start", "end")}
    goods += [("document", _without(DOC, "rules")), ("pathology", _without(DOC, "set_aside")),
              ("document", {"facts": [plain]})]  # no text, no offsets, no field or rule
    for name in ("sample", "assay", "reference", "rejected"):
        goods.append(("omics", _without(OMICS, name)))
    entries = [Entry(kind=k, name="x", date="2026-02-01", details=d) for k, d in goods]
    f = add_version(started(), entries, "v", now=NOW)
    assert PatientFile.from_dict(json.loads(json.dumps(f.to_dict()))) == f


def _without(d, key):
    return {k: v for k, v in d.items() if k != key}


def _variant(**kw):
    return {**SEQ, "variants": [{**SEQ["variants"][0], **kw}]}


def _cn(**kw):
    return {**SEQ, "copy_number": [{"gene": "ERBB2", "copies": 4.0, **kw}]}


def _seg(**kw):
    return {**SEQ, "segments": [{"chrom": "1", "start": 1, "end": 10, "log2": 0.1, **kw}]}


def _fact(**kw):
    return {**DOC, "facts": [{**DOC["facts"][0], **kw}]}


def _values(scale, **values):
    return {**OMICS, "scale": scale, "values": values}


NAN, INF = float("nan"), float("inf")
BAD_WAVE_2 = [  # (kind, details, the key the refusal names)
    ("sequencing", _variant(alt=31, depth=30), "details.variants[0].alt"),
    ("sequencing", _variant(alt=18.0), "details.variants[0].alt"),
    ("sequencing", _variant(alt=True), "details.variants[0].alt"),
    ("sequencing", _variant(alt="30"), "details.variants[0].alt"),
    ("sequencing", _variant(alt=-1), "details.variants[0].alt"),
    ("sequencing", _variant(depth=NAN), "details.variants[0].depth"),
    ("sequencing", _variant(depth=100.0), "details.variants[0].depth"),
    ("sequencing", _variant(alt=30, depth=10**9 + 1), "details.variants[0].depth"),
    ("sequencing", _variant(alt=10**400, depth=10**400), "details.variants[0].alt"),
    ("sequencing", _variant(alt=None, depth=10**400), "details.variants[0].depth"),
    ("sequencing", {**SEQ, "sample_type": "blood"}, "details.sample_type"),
    ("sequencing", {**SEQ, "sample_type": None}, "details.sample_type"),
    ("sequencing", {**SEQ, "sample_type": ["plasma"]}, "details.sample_type"),
    ("sequencing", {**SEQ, "site": 3}, "details.site"),
    ("sequencing", {**SEQ, "genome_build": None}, "details.genome_build"),
    ("sequencing", {**SEQ, "estimates_source": ["ABSOLUTE"]}, "details.estimates_source"),
    ("sequencing", {**SEQ, "detection_limit": 1}, "details.detection_limit"),
    ("sequencing", {**SEQ, "detection_limit": 0}, "details.detection_limit"),
    ("sequencing", {**SEQ, "detection_limit": NAN}, "details.detection_limit"),
    ("sequencing", {**SEQ, "detection_limit": "0.1%"}, "details.detection_limit"),
    ("sequencing", {**SEQ, "purity": 0}, "details.purity"),
    ("sequencing", {**SEQ, "purity": 1.01}, "details.purity"),
    ("sequencing", {**SEQ, "purity": INF}, "details.purity"),
    ("sequencing", {**SEQ, "purity": True}, "details.purity"),
    ("sequencing", {**SEQ, "tumor_fraction": -0.1}, "details.tumor_fraction"),
    ("sequencing", {**SEQ, "tumor_fraction": 1.5}, "details.tumor_fraction"),
    ("sequencing", {**SEQ, "tumor_fraction": NAN}, "details.tumor_fraction"),
    ("sequencing", {**SEQ, "panel": []}, "details.panel"),   # not stated is null, never []
    ("sequencing", {**SEQ, "panel": ()}, "details.panel"),
    ("sequencing", {**SEQ, "tumor_fraction": "0.1"}, "details.tumor_fraction"),
    ("sequencing", {**SEQ, "ploidy": 11}, "details.ploidy"),
    ("sequencing", {**SEQ, "ploidy": 0}, "details.ploidy"),
    ("sequencing", {**SEQ, "ploidy": NAN}, "details.ploidy"),
    ("sequencing", {**SEQ, "ploidy": "2"}, "details.ploidy"),
    ("sequencing", {**SEQ, "territory_mb": 0}, "details.territory_mb"),
    ("sequencing", {**SEQ, "territory_mb": INF}, "details.territory_mb"),
    ("sequencing", {**SEQ, "territory_mb": "38"}, "details.territory_mb"),
    ("sequencing", {**SEQ, "counts": [10, 4, 2]}, "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 10, "passed": 4}}, "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 10, "passed": 4.0, "protein_altering": 2}},
     "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 3, "passed": 4, "protein_altering": 2}},
     "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 10, "passed": 4, "protein_altering": 5}},
     "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 10, "passed": 4, "protein_altering": -1}},
     "details.counts"),
    ("sequencing", {**SEQ, "counts": {"records": 10, "passed": 4, "protein_altering": 2,
                                      "filtered": "yes"}}, "details.counts.filtered"),
    ("sequencing", {**SEQ, "tracked": "ESR1"}, "details.tracked"),
    ("sequencing", {**SEQ, "tracked": None}, "details.tracked"),
    ("sequencing", {**SEQ, "tracked": [{"gene": "ESR1"}]}, "details.tracked[0]"),
    ("sequencing", {**SEQ, "tracked": ["ESR1 p.D538G"]}, "details.tracked[0]"),
    ("sequencing", {**SEQ, "tracked": [{"gene": "ESR1", "change": "p.D538G", "depth": -1}]},
     "details.tracked[0].depth"),
    ("sequencing", {**SEQ, "tracked": [{"gene": "ESR1", "change": "p.D538G", "depth": 1.5}]},
     "details.tracked[0].depth"),
    ("sequencing", {**SEQ, "copy_number": {"ERBB2": 8}}, "details.copy_number"),
    ("sequencing", {**SEQ, "copy_number": ["ERBB2"]}, "details.copy_number[0]"),
    ("sequencing", {**SEQ, "copy_number": [{"copies": 2.0}]}, "details.copy_number[0]"),
    ("sequencing", _cn(copies=-1), "details.copy_number[0].copies"),
    ("sequencing", _cn(copies=NAN), "details.copy_number[0].copies"),
    ("sequencing", _cn(copies="8"), "details.copy_number[0].copies"),
    ("sequencing", _cn(call=3), "details.copy_number[0].call"),
    ("sequencing", _cn(call=-3), "details.copy_number[0].call"),
    ("sequencing", _cn(call=1.0), "details.copy_number[0].call"),
    ("sequencing", _cn(call=True), "details.copy_number[0].call"),
    ("sequencing", _cn(copies=None, call=None), "details.copy_number[0]"),
    ("sequencing", _cn(chrom=17), "details.copy_number[0].chrom"),
    ("sequencing", _cn(start=-5), "details.copy_number[0].start"),
    ("sequencing", _cn(start=1.5), "details.copy_number[0].start"),
    ("sequencing", _cn(start=0), "details.copy_number[0].start"),   # positions count from 1
    ("sequencing", _seg(start=0), "details.segments[0]"),
    ("sequencing", _seg(start=11), "details.segments[0]"),          # start after its end
    ("sequencing", {**SEQ, "panel": "TP53"}, "details.panel"),
    ("sequencing", {**SEQ, "panel": ["TP53", 7]}, "details.panel"),
    ("sequencing", {**SEQ, "panel": {"TP53": True}}, "details.panel"),
    ("sequencing", {**SEQ, "segments": "1:0-10"}, "details.segments"),
    ("sequencing", _seg(end=0), "details.segments[0]"),
    ("sequencing", _seg(end=-1), "details.segments[0]"),
    ("sequencing", _seg(start=-1), "details.segments[0]"),
    ("sequencing", _seg(start=0.5), "details.segments[0]"),
    ("sequencing", _seg(chrom=1), "details.segments[0]"),
    ("sequencing", _seg(log2=INF), "details.segments[0].log2"),
    ("sequencing", _seg(log2="0.1"), "details.segments[0].log2"),
    ("sequencing", _seg(copies=-0.5), "details.segments[0].copies"),
    ("sequencing", _seg(copies=NAN), "details.segments[0].copies"),
    ("sequencing", _seg(log2=None, copies=None), "details.segments[0]"),
    ("document", _fact(field=3), "details.facts[0].field"),
    ("pathology", _fact(rule=["status"]), "details.facts[0].rule"),
    ("document", _fact(start=0, end=99), "details.facts[0].start"),
    ("document", _fact(start=5, end=2), "details.facts[0].start"),
    ("document", _fact(start=0, end=None), "details.facts[0].start"),
    ("document", _fact(start=None, end=3), "details.facts[0].start"),
    ("document", _fact(start=-1, end=3), "details.facts[0].start"),
    ("document", _fact(start=0.0, end=3), "details.facts[0].start"),
    ("document", _fact(start=0, end=NAN), "details.facts[0].start"),
    ("document", {**DOC, "text": None}, "details.text"),
    ("document", {**DOC, "set_aside": "PR"}, "details.set_aside"),
    ("document", {**DOC, "set_aside": [{**DOC["set_aside"][0], "why": "unsure"}]},
     "details.set_aside[0]"),
    ("pathology", {**DOC, "set_aside": [_without(DOC["set_aside"][0], "sentence")]},
     "details.set_aside[0]"),
    ("pathology", {**DOC, "set_aside": [{**DOC["set_aside"][0], "value": 1}]},
     "details.set_aside[0]"),
    ("document", {**DOC, "rules": 1}, "details.rules"),
    ("omics", {**OMICS, "layer": "dna"}, "details.layer"),
    ("omics", _without(OMICS, "layer"), "details.layer"),
    ("omics", {**OMICS, "scale": "percent"}, "details.scale"),
    ("omics", _without(OMICS, "scale"), "details.scale"),
    ("omics", _without(OMICS, "values"), "details.values"),
    ("omics", {**OMICS, "values": [["ESR1", 1.0]]}, "details.values"),
    ("omics", {**OMICS, "values": {"X" * 65: 1.0}}, "details.values"),
    ("omics", {**OMICS, "values": {"": 1.0}}, "details.values"),
    ("omics", {**OMICS, "values": {" ESR1": 1.0}}, "details.values"),
    ("omics", _values("tpm", ESR1=NAN), "details.values.ESR1"),
    ("omics", _values("z-score", ESR1=INF), "details.values.ESR1"),
    ("omics", _values("tpm", ESR1="12"), "details.values.ESR1"),
    ("omics", _values("tpm", ESR1=True), "details.values.ESR1"),
    ("omics", _values("tpm", ESR1=None), "details.values.ESR1"),
    ("omics", _values("tpm", ESR1=-1), "details.values.ESR1"),
    ("omics", _values("counts", ESR1=-0.5), "details.values.ESR1"),
    ("omics", _values("beta", ESR1=1.2), "details.values.ESR1"),
    ("omics", _values("beta", ESR1=-0.1), "details.values.ESR1"),
    ("omics", {**OMICS, "reference": "TCGA"}, "details.reference"),
    ("omics", {**OMICS, "reference": {"name": " "}}, "details.reference"),
    ("omics", {**OMICS, "reference": {"name": "cohort", "n": 0}}, "details.reference"),
    ("omics", {**OMICS, "reference": {"name": "cohort", "n": 4.0}}, "details.reference"),
    ("omics", {**OMICS, "sample": 1}, "details.sample"),
    ("omics", {**OMICS, "assay": None}, "details.assay"),
    ("omics", {**OMICS, "rejected": -1}, "details.rejected"),
    ("omics", {**OMICS, "rejected": 1.0}, "details.rejected"),
]


@pytest.mark.parametrize("kind, details, key", BAD_WAVE_2)
def test_the_wave_2_keys_are_refused_when_wrong(kind, details, key):
    test_details_the_workbenches_read_are_checked_by_kind(kind, details, key)


def test_negative_values_stay_valid_on_signed_scales():
    for scale in ("log2", "log2(tpm+1)", "z-score", "m-value", "other"):
        add_version(started(), [Entry(kind="omics", name="x", details=_values(scale, A=-4.5))],
                    "v", now=NOW)


def test_an_omics_entry_holds_at_most_60000_features():
    from tumorkit.model import OMICS_MAX_FEATURES
    assert OMICS_MAX_FEATURES == 60_000
    many = {f"G{i}": 1.0 for i in range(OMICS_MAX_FEATURES)}
    add_version(started(), [Entry(kind="omics", name="x", details={**OMICS, "values": many})],
                "v", now=NOW)
    many["one more"] = 1.0
    with pytest.raises(ValueError, match=re.escape("details.values:")):
        add_version(started(), [Entry(kind="omics", name="x", details={**OMICS, "values": many})],
                    "v", now=NOW)


def test_read_counts_and_the_new_lists_have_caps():
    from tumorkit.model import LIST_CAPS, MAX_READS, _check_details
    assert MAX_READS == 10**9
    assert LIST_CAPS == {"copy_number": 50_000, "segments": 50_000, "tracked": 5_000,
                         "set_aside": 5_000}
    _check_details("sequencing", _variant(alt=MAX_READS, depth=MAX_READS))
    _check_details("sequencing", {**SEQ, "tracked": [  # the reads that covered a tracked variant
        {"gene": "ESR1", "change": "p.D538G", "depth": 40},
        {"gene": "ESR1", "change": "p.Y537S", "depth": None}]})
    rows = {"copy_number": {"gene": "ERBB2", "copies": 2.0}, "tracked": SEQ["tracked"][0],
            "segments": {"chrom": "1", "start": 1, "end": 1, "copies": 2.0},
            "set_aside": DOC["set_aside"][0]}
    for key, cap in LIST_CAPS.items():
        kind, base = ("document", DOC) if key == "set_aside" else ("sequencing", SEQ)
        _check_details(kind, {**base, key: [rows[key]] * cap})
        with pytest.raises(ValueError, match=re.escape(f"details.{key}: at most {cap:,}")):
            _check_details(kind, {**base, key: [rows[key]] * (cap + 1)})


def test_the_checks_raise_only_value_error_on_nested_huge_or_odd_input():
    from tumorkit.model import _check_details
    deep = []
    for _ in range(100_000):  # built without recursion
        deep = [deep]
    odd = (deep, {"a": deep}, 10**400, -(10**400), INF, NAN, object(), b"x", "x" * 200_000,
           {1: 2}, (1, 2))
    keys = {"sequencing": [*SEQ, "variants[0]"], "document": [*DOC, "facts[0]"],
            "omics": [*OMICS, "values[A]"]}
    base = {"sequencing": SEQ, "document": DOC, "omics": OMICS}
    for kind, names in keys.items():
        for name in names:
            for value in odd:
                d = dict(base[kind])
                if name == "variants[0]":
                    d["variants"] = [value]
                elif name == "facts[0]":
                    d["facts"] = [value]
                elif name == "values[A]":
                    d["values"] = {"A": value}
                else:
                    d[name] = value
                try:
                    _check_details(kind, d)
                except ValueError:
                    pass
    for value in odd:  # inside copy numbers, segments, tracked rows and set-aside matches
        for d in (_cn(copies=value), _cn(call=value), _cn(start=value), _seg(end=value),
                  _seg(log2=value), {**SEQ, "tracked": [value]}, _fact(start=0, end=value),
                  {**DOC, "set_aside": [value]}, {**OMICS, "reference": value},
                  {**OMICS, "values": {value if isinstance(value, str) else "A": 1}}):
            kind = "omics" if "layer" in d else "document" if "facts" in d else "sequencing"
            try:
                _check_details(kind, d)
            except ValueError:
                pass
    huge = {**SEQ, "variants": [SEQ["variants"][0]] * 50_000,
            "segments": [{"chrom": "1", "start": i + 1, "end": i + 1, "copies": 2.0}
                         for i in range(50_000)]}
    _check_details("sequencing", huge)


def test_a_file_written_before_the_wave_2_contract_saves_byte_for_byte_the_same(tmp_path):
    from tumorkit import synthetic
    from tumorkit.store import Store
    files = synthetic.build()
    assert [f.id for f in files] == ["SYN-BREAST-001", "SYN-CRC-001"]
    one, two = Store(tmp_path / "one"), Store(tmp_path / "two")
    for f in files:
        assert PatientFile.from_dict(json.loads(json.dumps(f.to_dict()))) == f
        one.save(f)
        two.save(one.load(f.id))
        name = f"{f.id}.json"
        assert (tmp_path / "one" / name).read_bytes() == (tmp_path / "two" / name).read_bytes()


def test_omics_is_a_kind_and_a_test_on_the_timeline():
    from tumorkit import timeline
    from tumorkit.model import KINDS
    assert KINDS[-1] == "omics" and KINDS.index("evidence") == len(KINDS) - 2
    assert timeline.lane("omics") == "Tests"
    f = add_version(started(), [Entry(kind="omics", name="RNA", date="2026-02-01",
                                      details=OMICS)], "v", now=NOW)
    assert [r["lane"] for r in timeline.events(f)] == ["Tests"]


def test_details_nested_too_deeply_are_refused_not_raised():
    deep = inner = []
    for _ in range(100_000):
        inner.append([])
        inner = inner[0]
    with pytest.raises(ValueError, match="nested too deeply"):
        add_version(started(), [Entry(kind="event", name="x", details={"note": deep})], "v",
                    now=NOW)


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
