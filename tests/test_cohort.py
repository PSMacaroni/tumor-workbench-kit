"""Cohort: rows, the strip, search, similar files and position, on hand-written synthetic files."""

import json
import time

import pytest

from tumorkit import cohort
from tumorkit.model import PLACEHOLDER, Entry, PatientFile, add_version, new_file
from tumorkit.store import Store

NOW = "2026-01-01T00:00:00+00:00"


def lab(day, v, analyte="CA 15-3", unit="U/mL", low=None, high=30.0):
    return Entry(kind="lab", name=analyte, date=day, workbench="labs", result=f"{v} {unit}",
                 details={"analyte": analyte, "value": v, "unit": unit, "low": low, "high": high,
                          "ref_source": "the lab report", "ref_cite": "", "known": True,
                          "reported": f"{v} {unit}"})


def seq(day, variants):
    return Entry(kind="sequencing", name="Tumor panel", date=day, workbench="sequencing",
                 details={"sample": "T1", "assay": "panel", "panel": None, "rejected": 0,
                          "variants": [{"gene": g, "change": c, "consequence": "missense",
                                        "vaf": 0.3, "alt": None, "depth": None}
                                       for g, c in variants]})


def doc(day, facts):
    return Entry(kind="pathology", name="Pathology report", date=day, workbench="documents",
                 details={"doc_type": "pathology report", "text": "", "pages": 1,
                          "attachment": None, "queued_reason": "",
                          "facts": [{"name": n, "value": v, "sentence": f"{n} {v}."}
                                    for n, v in facts]})


def scan(day, status, sites=()):
    return Entry(kind="imaging", name="CT chest", date=day, workbench="imaging",
                 details={"modality": "CT", "body_part": "chest", "description": "", "text": "",
                          "read": {"status": status, "new_sites": list(sites), "set_aside": []},
                          "header": None, "attachment": None})


def treat(name, day):
    return Entry(kind="treatment", name=name, date=day, details={"intent": "", "note": ""})


def make(file_id, cancer, stage, entries=(), kind="synthetic", diagnosis="ductal carcinoma"):
    profile = {"stage": stage, "diagnosis": diagnosis} if stage else {}
    f = new_file(file_id, f"Synthetic patient {file_id}", cancer, kind=kind, profile=profile,
                 now=NOW)
    return add_version(f, entries, "v", now=NOW) if entries else f


def six():
    """Five breast files and one colorectal file, all synthetic, written by hand."""
    return [
        make("SYN-A", "breast", "II", [
            lab("2026-01-05", 20), seq("2026-01-10", [("PIK3CA", "p.H1047R")]),
            treat("Letrozole", "2026-02-01"), doc("2026-01-08", [("grade", "2")])]),
        make("SYN-B", "breast", "II", [
            lab("2026-01-05", 25), lab("2026-03-05", 40),
            seq("2026-01-10", [("PIK3CA", "p.H1047R")]), treat("letrozole ", "2026-02-01")]),
        make("SYN-C", "breast", "III", [
            lab("2026-01-05", 35), seq("2026-01-10", [("PIK3CA", "p.E545K"), ("TP53", "p.R175H")]),
            scan("2026-04-01", "progression", ["bone"])]),
        make("SYN-D", "breast", "II", [lab("2026-01-05", 10), doc("2026-01-08", [("grade", "2")])]),
        make("SYN-E", "breast", "I", [lab("2026-01-05", 50)]),
        make("SYN-F", "colorectal", "III (clinical)", [
            lab("2026-01-05", 4.0, "CEA", "ng/mL", None, 5.0),
            seq("2026-01-10", [("KRAS", "p.G12D")]),
            treat("FOLFOX", "2026-02-01"), scan("2026-05-01", "progression", ["liver"])],
            diagnosis="adenocarcinoma of the colon"),
    ]


@pytest.fixture
def store(tmp_path):
    s = Store(tmp_path)
    for f in six():
        s.save(f)
    return s


def by_id(files):
    return {f.id: f for f in files}


# ------------------------------------------------------------------------------------- load

def test_load_reads_every_file_in_id_order(store):
    assert [f.id for f in cohort.load(store)] == [f"SYN-{c}" for c in "ABCDEF"]


def test_load_of_an_empty_store_is_empty(tmp_path):
    assert cohort.load(Store(tmp_path)) == []


def test_load_skips_an_unreadable_file(store):
    (store.root / "BROKEN-1.json").write_text(json.dumps({"schema": 2}), encoding="utf-8")
    (store.root / "BROKEN-2.json").write_text("{not json", encoding="utf-8")
    assert "BROKEN-1" not in [f.id for f in cohort.load(store)]
    assert len(cohort.load(store)) == 6
    assert set(store.problems()) == {"BROKEN-1", "BROKEN-2"}


# -------------------------------------------------------------------------------------- row

def test_row_holds_the_worklist_fields_as_plain_json():
    r = cohort.row(by_id(six())["SYN-B"])
    assert json.loads(json.dumps(r, allow_nan=False)) == r
    assert r["id"] == "SYN-B" and r["kind"] == "synthetic" and r["cancer"] == "breast"
    assert r["stage"] == "II" and r["diagnosis"] == "ductal carcinoma"
    assert r["versions"] == 2 and r["last_date"] == "2026-03-05"
    assert r["counts"] == {"lab": 2, "sequencing": 1, "treatment": 1}
    assert r["alerts"] == 1 and "CA 15-3 rose 60 percent" in r["top_alert"]
    assert r["top_consequence"] == 2 and r["problem"] is None
    assert r["labs"] == {"CA 15-3": {"value": 40, "unit": "U/mL", "flag": "high",
                                     "date": "2026-03-05"}}


def test_row_of_a_file_with_no_entries():
    r = cohort.row(make("SYN-0", "breast", None))
    assert r["counts"] == {} and r["last_date"] is None and r["labs"] == {}
    assert r["alerts"] == 0 and r["top_alert"] is None and r["top_consequence"] is None
    assert r["stage"] is None and r["diagnosis"] is None and r["versions"] == 1


def test_row_of_a_lab_with_no_interval_says_so():
    f = make("SYN-0", "breast", "I", [lab("2026-01-05", 7, low=None, high=None)])
    assert cohort.row(f)["labs"]["CA 15-3"]["flag"] == "no interval"


def test_an_evidence_entry_is_counted_but_is_not_a_test_date():
    ev = Entry(kind="evidence", name="CIViC EID1", details={
        "source": "CIViC", "ref": "EID1", "statement": "a synthetic statement"})
    r = cohort.row(add_version(make("SYN-0", "breast", "I", [lab("2026-01-05", 7)]), [ev], "e",
                               now=NOW))
    assert r["counts"] == {"lab": 1, "evidence": 1} and r["last_date"] == "2026-01-05"


def hand_edited():
    """A synthetic file whose JSON was edited by hand: odd profile values and details keys of
    the wrong type where the model does not check them."""
    f = make("SYN-H", "breast", "II", [
        scan("2026-01-01", "progression", ["bone"]), seq("2026-01-02", [("PIK3CA", "p.H1047R")]),
        treat("Letrozole", "2026-01-03"), lab("2026-01-04", 12)])
    data = f.to_dict()
    data["versions"][0]["profile"] = {"stage": {"odd": 1}, "diagnosis": 5, "sex": None,
                                      "biomarkers": {"ER": ["x"], "PR": "positive"},
                                      "notes": [1, "two", {"x": 3}], "smoker": True}
    entries = {e["kind"]: e for e in data["entries"]}
    entries["imaging"]["details"]["read"]["new_sites"] = [3, None, "liver"]
    entries["sequencing"]["details"]["variants"][0]["consequence"] = 7
    entries["treatment"]["details"] = {"intent": 5, "facts": "not a list", "variants": [1, "x"],
                                       "read": "not an object"}
    return PatientFile.from_dict(json.loads(json.dumps(data)))


def test_a_hand_edited_file_stops_no_function():
    f = hand_edited()
    r = cohort.row(f)
    assert r["stage"] is None and r["diagnosis"] == "5"
    assert json.loads(json.dumps(r)) == r
    assert [h["matched"] for h in cohort.search([f], "liver")] == ["imaging read"]
    assert [h["snippet"] for h in cohort.search([f], "positive")] == ["PR: positive"]
    assert cohort.search([f], "two")[0]["snippet"] == "1, two"
    assert cohort.similar([f, *six()], f)[0]["file"] == "SYN-A"
    assert cohort.position([f, *six()], f, "CA 15-3")["rank"] == 2
    assert cohort.strip([f])["by_stage"] == {"not recorded": 1}


def test_a_profile_number_too_large_for_a_float_stops_nothing():
    huge = int("1" * 400)
    f = make("SYN-0", "breast", None, [lab("2026-01-05", 20)])
    f = add_version(f, profile={"stage": huge, "diagnosis": huge, "notes": [huge],
                                "biomarkers": {"ER": huge}}, now=NOW)
    f = PatientFile.from_dict(json.loads(json.dumps(f.to_dict())))  # as a store loads it
    r = cohort.row(f)
    assert r["stage"] is None and r["diagnosis"] is None
    assert cohort.table([f]) == [r] and cohort.strip([f])["by_stage"] == {"not recorded": 1}
    assert cohort.search([f], "111") == []
    assert cohort.similar([f, *six()], f)[0]["file"] == "SYN-A"
    assert cohort.position([f, *six()], f, "CA 15-3")["rank"] == 2  # 20 ties SYN-A's 20


def test_strip_takes_the_rows_a_caller_already_has(monkeypatch):
    files = six()
    rows = cohort.table(files)
    monkeypatch.setattr(cohort, "row", lambda f: pytest.fail("the rows were computed again"))
    assert cohort.strip(files, rows)["files"] == 6


def _breaking_labs(monkeypatch):
    import dataclasses

    from tumorkit import workbench

    def boom(file):
        raise KeyError("value")

    wb = workbench.load_all()["labs"]
    monkeypatch.setitem(workbench.REGISTRY, "labs", dataclasses.replace(wb, alerts=boom))


def test_a_file_a_workbench_cannot_read_keeps_its_row(monkeypatch):
    _breaking_labs(monkeypatch)
    r = cohort.row(six()[0])
    assert r["alerts"] is None and "KeyError" in r["problem"] and r["id"] == "SYN-A"
    s = cohort.strip(six())
    assert s["problems"] == 6 and s["with_alerts"] == 0


# ------------------------------------------------------------------------------ table, strip

def test_table_is_one_row_per_file_in_order():
    assert [r["id"] for r in cohort.table(six())] == [f"SYN-{c}" for c in "ABCDEF"]
    assert cohort.table([]) == []
    assert len(cohort.table(six()[:1])) == 1


def test_strip_counts_across_files():
    files = six() + [make("PUB-1", "breast", "II", kind="public"),
                     make("LOC-1", "breast", None, kind="local")]
    assert cohort.strip(files) == {
        "files": 8, "by_cancer": {"breast": 7, "colorectal": 1},
        "by_stage": {"I": 1, "II": 4, "III": 1, "III (clinical)": 1, "not recorded": 1},
        "with_alerts": 3, "problems": 0, "synthetic": 6, "public": 1, "local": 1}


def test_strip_of_no_files_and_one_file():
    assert cohort.strip([]) == {"files": 0, "by_cancer": {}, "by_stage": {}, "with_alerts": 0,
                                "problems": 0, "synthetic": 0, "public": 0, "local": 0}
    assert cohort.strip(six()[:1])["files"] == 1


def test_strip_and_table_over_a_store_with_an_unreadable_file(store):
    (store.root / "BROKEN-1.json").write_text("[]", encoding="utf-8")
    files = cohort.load(store)
    assert cohort.strip(files)["files"] == 6 and len(cohort.table(files)) == 6


# ----------------------------------------------------------------------------------- search

def test_search_finds_variants_facts_reads_treatments_and_the_profile():
    files = six()
    pik = cohort.search(files, "pik3ca")
    assert [(h["file"], h["matched"]) for h in pik] == [
        ("SYN-A", "variant"), ("SYN-B", "variant"), ("SYN-C", "variant")]
    assert pik[0]["snippet"] == "PIK3CA p.H1047R" and pik[0]["kind"] == "sequencing"
    assert pik[0]["entry"] == by_id(files)["SYN-A"].active[1].id
    grade = cohort.search(files, "GRADE")
    assert {(h["file"], h["matched"]) for h in grade} == {("SYN-A", "fact grade"),
                                                           ("SYN-D", "fact grade")}
    assert [h["file"] for h in cohort.search(files, "bone")] == ["SYN-C"]
    assert [h["file"] for h in cohort.search(files, "letrozole")] == ["SYN-A", "SYN-B"]
    colon = cohort.search(files, "colon")
    assert colon == [{"file": "SYN-F", "entry": "profile", "kind": "profile",
                      "matched": "profile diagnosis", "snippet": "adenocarcinoma of the colon"}]
    assert cohort.search(files, "rose") == []  # alerts are not searched, entries are


def test_search_keeps_the_kinds_asked_for():
    files = six()
    assert cohort.search(files, "pik3ca", kinds=["lab"]) == []
    assert {h["kind"] for h in cohort.search(files, "ductal", kinds="profile")} == {"profile"}
    assert cohort.search(files, "ductal", kinds=["sequencing"]) == []
    assert len(cohort.search(files, "ca 15-3", kinds=("lab",))) == 6  # each lab's name
    every = cohort.search(files, "pik3ca")
    for odd in (5, 1.5, {"lab": 1}.keys(), object()):  # not a list of kinds: no filter
        assert cohort.search(files, "pik3ca", kinds=odd) == every
    assert cohort.search(files, "pik3ca", kinds=[5, "sequencing"]) == every


@pytest.mark.parametrize("query", ["", "   ", "\n\t", "x" * 10_000, None, 42, b"PIK3CA"])
def test_an_empty_long_or_odd_query_finds_nothing(query):
    assert cohort.search(six(), query) == []


@pytest.mark.parametrize("query", ["(", "[", "*", ".*", "\\", "a|b", "?", "%", "$^", "'\"",
                                   "(clinical)", "p.H1047R", "ca 15-3"])
def test_special_characters_are_plain_text(query):
    hits = cohort.search(six(), query)
    assert all(query.casefold() in h["snippet"].casefold() for h in hits)
    if query in ("(clinical)", "p.H1047R"):
        assert hits


def test_a_snippet_is_at_most_120_characters_around_the_match():
    text = "word " * 100 + "HER2 equivocal" + " word" * 100
    f = make("SYN-0", "breast", "I", [doc("2026-01-01", [("note", text)])])
    [hit] = cohort.search([f], "her2 equivocal")
    assert len(hit["snippet"]) <= 120 and "HER2 equivocal" in hit["snippet"]
    assert hit["snippet"].startswith("…") and hit["snippet"].endswith("…")


def test_the_limit_and_files_with_nothing():
    assert len(cohort.search(six(), "ca 15-3", limit=2)) == 2
    assert cohort.search(six(), "ca 15-3", limit=0) == []
    assert cohort.search([], "pik3ca") == []
    assert cohort.search([make("SYN-0", "breast", None)], "pik3ca") == []
    assert len(cohort.search(six()[:1], "pik3ca")) == 1


def test_search_over_a_store_with_an_unreadable_file(store):
    (store.root / "BROKEN-1.json").write_text("{}", encoding="utf-8")
    assert len(cohort.search(cohort.load(store), "pik3ca")) == 3


def test_search_of_500_files_takes_under_two_seconds():
    base = six()
    files = [PatientFile.from_dict({**f.to_dict(), "id": f"SYN-{i:04d}"})
             for i in range(500) for f in [base[i % 6]]]
    start = time.perf_counter()
    for query in ("pik3ca", "nothing matches this", "grade", "ductal"):
        cohort.search(files, query, limit=10_000)
    assert time.perf_counter() - start < 2.0


# ---------------------------------------------------------------------------------- similar

def test_similar_ranks_by_the_weighted_count_with_its_reasons():
    files = six()
    out = cohort.similar(files, files[0])
    assert [(r["file"], r["score"]) for r in out] == [
        ("SYN-B", 9), ("SYN-D", 6), ("SYN-C", 4), ("SYN-E", 3)]
    assert out[0]["reasons"] == [
        {"feature": "cancer", "shared": ["breast"], "weight": 3, "points": 3},
        {"feature": "stage", "shared": ["II"], "weight": 2, "points": 2},
        {"feature": "variant", "shared": ["PIK3CA p.H1047R"], "weight": 2, "points": 2},
        {"feature": "gene", "shared": ["PIK3CA"], "weight": 1, "points": 1},
        {"feature": "treatment", "shared": ["letrozole"], "weight": 1, "points": 1}]
    assert all(r["weights"] == PLACEHOLDER and cohort.LOOKUP in r["text"] for r in out)
    assert "placeholder" in cohort.SIMILAR_NOTE and cohort.WEIGHTS_SOURCE.kind == PLACEHOLDER


def test_similar_reads_drugs_as_the_treatment_page_does_and_skips_facts_of_one_specimen():
    facts = [("Margins", "clear"), ("Grade", "2")]
    a = make("SYN-A", "breast", None, [treat("Herceptin 6 mg/kg q3w", "2026-02-01"),
                                       doc("2026-01-08", facts)])
    b = make("SYN-B", "breast", None, [treat("Trastuzumab", "2026-02-01"),
                                       doc("2026-01-08", facts)])
    [r] = cohort.similar([a, b], a)
    shared = {x["feature"]: x["shared"] for x in r["reasons"]}
    assert shared == {"cancer": ["breast"], "treatment": ["trastuzumab"], "fact": ["Grade: 2"]}


def test_the_reasons_are_true_of_both_files():
    files = six()
    for f in files:
        for r in cohort.similar(files, f, k=10):
            other = by_id(files)[r["file"]]
            assert r["score"] == sum(x["weight"] * len(x["shared"]) for x in r["reasons"])
            for x in r["reasons"]:
                for item in x["shared"]:
                    for g in (f, other):  # checked against each file itself, not features()
                        assert _holds(g, x["feature"], item), (g.id, x["feature"], item)


def _holds(f, feature, item) -> bool:
    item = item.casefold()
    variants = [v for e in f.active if e.kind == "sequencing" for v in e.details["variants"]]
    return {
        "cancer": lambda: f.cancer == item,
        "stage": lambda: f.profile.get("stage", "").casefold() == item,
        "variant": lambda: any(f"{v['gene']} {v['change']}".casefold() == item for v in variants),
        "gene": lambda: any(v["gene"].casefold() == item for v in variants),
        "lab flag": lambda: _latest_flag_is(f, item),
        "treatment": lambda: any(item in e.name.casefold() for e in f.active
                                 if e.kind == "treatment"),  # the drug, read out of the name
        "fact": lambda: any(f"{x['name']}: {x['value']}".casefold() == item
                            for e in f.active for x in e.details.get("facts", [])),
    }[feature]()


def _latest_flag_is(f, item) -> bool:
    """``item`` ("ca 15-3 high") names an analyte whose latest dated value is above its high
    end or below its low end, read from the file's lab entries."""
    latest = {}
    for e in sorted((e for e in f.active if e.kind == "lab" and e.date), key=lambda e: e.date):
        latest[e.details["analyte"]] = e.details
    for analyte, d in latest.items():
        high = d["high"] is not None and d["value"] > d["high"]
        low = d["low"] is not None and d["value"] < d["low"]
        if (high or low) and f"{analyte} {'high' if high else 'low'}".casefold() == item:
            return True
    return False


def test_the_lab_flag_reason_is_checked_against_the_latest_value():
    a = make("SYN-1", "breast", "I", [lab("2026-01-01", 50), lab("2026-02-01", 60)])
    b = make("SYN-2", "breast", "II", [lab("2026-01-01", 40)])
    [r] = cohort.similar([a, b], a)
    assert {"feature": "lab flag", "shared": ["CA 15-3 high"], "weight": 1,
            "points": 1} in r["reasons"]
    assert _latest_flag_is(a, "ca 15-3 high") and _latest_flag_is(b, "ca 15-3 high")
    fell = make("SYN-3", "breast", "II", [lab("2026-01-01", 40), lab("2026-02-01", 20)])
    assert not _latest_flag_is(fell, "ca 15-3 high")  # high once, in range at the latest
    assert all(x["feature"] != "lab flag" for x in cohort.similar([a, fell], a)[0]["reasons"])


def test_a_file_is_never_similar_to_itself():
    files = six()
    copy = PatientFile.from_dict(files[0].to_dict())
    for f in files:
        assert f.id not in [r["file"] for r in cohort.similar(files + [copy], f, k=10)]


def test_ties_come_out_in_a_stable_order():
    files = [make(i, "breast", "II", [seq("2026-01-01", [("TP53", "p.R175H")])])
             for i in ("SYN-Z", "SYN-M", "SYN-Q", "SYN-A")]
    first = [r["file"] for r in cohort.similar(files, files[0])]
    assert first == ["SYN-A", "SYN-M", "SYN-Q"]
    assert [r["file"] for r in cohort.similar(files[::-1], files[0])] == first


def test_similar_with_k_and_few_files():
    files = six()
    assert len(cohort.similar(files, files[0], k=1)) == 1
    for k in (0, -1, True, "5", None):
        assert cohort.similar(files, files[0], k=k) == []
    assert cohort.similar([], files[0]) == []
    assert cohort.similar(files[:1], files[0]) == []  # only itself
    assert cohort.similar(files, make("SYN-0", "lung", None)) == []  # shares nothing


def test_a_synthetic_file_is_compared_only_with_synthetic_files():
    files = six() + [make("LOC-1", "breast", "II", [seq("2026-01-01", [("PIK3CA", "p.H1047R")])],
                          kind="local")]
    assert "LOC-1" not in [r["file"] for r in cohort.similar(files, files[0], k=10)]
    assert cohort.similar(files, files[-1]) == []


def test_similar_over_a_store_with_an_unreadable_file(store):
    (store.root / "BROKEN-1.json").write_text("{}", encoding="utf-8")
    files = cohort.load(store)
    assert cohort.similar(files, files[0])[0]["file"] == "SYN-B"
    assert cohort.position(files, files[0], "CA 15-3")["rank"] == 2


# --------------------------------------------------------------------------------- position

def test_position_among_five_files_of_the_same_cancer():
    files = six()
    p = cohort.position(files, files[0], "CA 15-3")  # 20 among 10, 20, 35, 40, 50
    assert p["n"] == 5 and p["rank"] == 2 and p["percentile"] == 25.0 and p["median"] == 35
    assert p["value"] == 20 and p["unit"] == "U/mL" and p["date"] == "2026-01-05"
    assert "reason" not in p and "not a prognosis" in p["text"]
    assert json.loads(json.dumps(p)) == p


def test_equal_values_count_half():
    files = [make(f"SYN-{i}", "breast", "I", [lab("2026-01-01", v)])
             for i, v in enumerate([10, 20, 20, 30, 40])]
    p = cohort.position(files, files[1], "CA 15-3")
    assert p["rank"] == 2 and p["percentile"] == 37.5 and p["median"] == 20


def test_fewer_than_five_files_gives_the_reason():
    files = six()
    p = cohort.position(files, files[5], "CEA")
    assert p["n"] == 1 and "rank" not in p
    assert p["reason"] == ("1 synthetic file of colorectal cancer holds CEA in ng/mL; a "
                           "position needs at least 5")
    assert "rank" not in cohort.position(files[:4], files[0], "CA 15-3")
    assert "reason" in cohort.position([], files[0], "CA 15-3")


def test_position_of_an_analyte_the_file_lacks_or_an_odd_name():
    files = six()
    for analyte in ("CEA", "", None, 3, "x" * 500):
        p = cohort.position(files, files[0], analyte)
        assert "rank" not in p and p["reason"] and len(p["analyte"]) <= 40


def test_the_reason_quotes_at_most_40_characters_of_the_unit_and_cancer():
    f = make("SYN-0", "c" * 300, "I", [lab("2026-01-01", 3, unit="u" * 300)])
    reason = cohort.position([f], f, "CA 15-3")["reason"]
    assert "u" * 40 in reason and "u" * 41 not in reason
    assert "c" * 40 in reason and "c" * 41 not in reason


def test_position_leaves_out_other_units_and_other_kinds():
    files = six() + [make("SYN-U", "breast", "I", [lab("2026-01-01", 22, unit="kU/L")]),
                     make("LOC-1", "breast", "I", [lab("2026-01-01", 1)], kind="local")]
    p = cohort.position(files, files[0], "CA 15-3")
    assert p["n"] == 5 and p["other_units"] == 1 and p["rank"] == 2


def test_position_of_a_lab_with_no_interval():
    files = [make(f"SYN-{i}", "breast", "I", [lab("2026-01-01", v, low=None, high=None)])
             for i, v in enumerate([1, 2, 3, 4, 5])]
    assert cohort.position(files, files[4], "CA 15-3")["rank"] == 5
