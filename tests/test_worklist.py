"""The worklist: rows, sorts, filters, the address round trip and what changed since a file was
last opened, on hand-written synthetic files and rows."""

import pytest

from tests.test_cohort import NOW, _breaking_labs, lab, six
from tumorkit import worklist
from tumorkit.model import add_version
from tumorkit.review import Ledger, Mark


def r(i, stage=None, updated="2026-01-01", alerts=(), kind="synthetic", genes=(), holds=(),
      versions=1):
    """A row as ``worklist.row`` writes it; ``alerts`` as (key, consequence, open)."""
    items = [{"key": k, "what": f"alert {k}", "consequence": c, "evidence": "observed", "open": o,
              "changed_since_marked": False} for k, c, o in alerts]
    return {"id": i, "title": f"Synthetic patient {i}", "cancer": "breast", "stage": stage,
            "diagnosis": None, "kind": kind, "versions": versions, "genes": list(genes),
            "holds": list(holds), "alerts": items, "open": sum(o for _, _, o in alerts),
            "changed_since_marked": 0, "updated": updated, "latest_event": "Labs from CSV",
            "problem": None}


def broken(i):
    return {**r(i), "alerts": None, "open": None, "changed_since_marked": None,
            "problem": "a workbench cannot read it"}


def ids(rows):
    return [x["id"] for x in rows]


# ------------------------------------------------------------------------------------- rows

def test_a_row_says_what_the_file_holds_and_its_open_alerts():
    by_id = {x["id"]: x for x in worklist.rows(six())}
    b = by_id["SYN-B"]
    assert b["kind"] == "synthetic" and b["stage"] == "II" and b["genes"] == ["PIK3CA"]
    assert {"labs", "sequencing", "treatment"} <= set(b["holds"])
    assert b["open"] == 1 and len(b["alerts"]) == 1 and b["alerts"][0]["open"]
    assert b["updated"] == NOW and b["latest_event"] == "v" and b["versions"] == 2
    assert by_id["SYN-A"]["open"] == 0 and by_id["SYN-F"]["genes"] == ["KRAS"]
    assert by_id["SYN-F"]["kind"] == "synthetic"


def test_an_alert_with_a_review_mark_is_no_longer_open(tmp_path):
    f = next(x for x in six() if x.id == "SYN-B")
    [alert] = worklist.row(f)["alerts"]
    ledger = Ledger(tmp_path)
    ledger.add(Mark(file_id=f.id, key=alert["key"], what="alert", verdict="unsure", at=NOW,
                    version=2, text=alert["what"]))
    marked = worklist.row(f, ledger)       # the same words as marked: it stays closed
    assert marked["open"] == 0 and not marked["alerts"][0]["open"]
    assert marked["changed_since_marked"] == 0
    assert worklist.top_open(marked) is None and worklist.top_open(worklist.row(f))
    ledger.withdraw(f.id, alert["key"])
    assert worklist.row(f, ledger)["open"] == 1


def test_an_alert_reworded_after_its_mark_is_open_again(tmp_path):
    from tests.test_timeline import breast_file, ca153

    f = breast_file([28, 44])
    [alert] = worklist.row(f)["alerts"]
    ledger = Ledger(tmp_path)
    ledger.add(Mark(file_id=f.id, key=alert["key"], what="alert", verdict="agree", at=NOW,
                    version=2, text=alert["what"]))
    assert worklist.row(f, ledger)["open"] == 0
    g = add_version(f, [ca153(3, 80)], "Labs from CSV", now=NOW)   # same key, new words
    x = worklist.row(g, ledger)
    [now] = x["alerts"]
    assert now["key"] == alert["key"] and "80" in now["what"]
    assert x["open"] == 1 and x["changed_since_marked"] == 1 and now["changed_since_marked"]
    assert worklist.top_open(x) == now
    before = worklist.seen(worklist.row(f, ledger))
    assert worklist.changed_since(x, before) == "1 new version (Labs from CSV); 1 new open alert"


def test_a_mark_without_words_closes_its_alert_and_is_not_counted_changed(tmp_path):
    f = next(x for x in six() if x.id == "SYN-B")
    [alert] = worklist.row(f)["alerts"]
    ledger = Ledger(tmp_path)
    ledger.add(Mark(file_id=f.id, key=alert["key"], what="alert", verdict="agree", at=NOW,
                    version=2))                       # text left at its default, ""
    x = worklist.row(f, ledger)
    assert x["open"] == 0 and x["changed_since_marked"] == 0
    assert not x["alerts"][0]["open"] and not x["alerts"][0]["changed_since_marked"]


def test_each_workbench_runs_once_for_a_row(monkeypatch):
    import dataclasses

    from tumorkit import workbench

    calls = []
    wb = workbench.load_all()["labs"]
    monkeypatch.setitem(workbench.REGISTRY, "labs", dataclasses.replace(
        wb, alerts=lambda file: calls.append(file.id) or wb.alerts(file)))
    worklist.row(next(x for x in six() if x.id == "SYN-B"))
    assert calls == ["SYN-B"]


def test_a_mark_on_a_finding_with_the_same_key_closes_no_alert(tmp_path):
    f = next(x for x in six() if x.id == "SYN-B")
    [alert] = worklist.row(f)["alerts"]
    ledger = Ledger(tmp_path)
    ledger.add(Mark(file_id=f.id, key=alert["key"], what="finding", verdict="agree", at=NOW,
                    version=2, text=alert["what"]))
    x = worklist.row(f, ledger)
    assert x["open"] == 1 and x["changed_since_marked"] == 0


def test_a_file_a_workbench_cannot_read_still_gets_a_row(monkeypatch):
    _breaking_labs(monkeypatch)
    x = worklist.row(six()[0])
    assert x["alerts"] is None and x["open"] is None and "KeyError" in x["problem"]


def test_genes_skip_what_a_hand_edited_file_holds_that_is_not_a_gene():
    f = six()[0]
    bad = [e for e in f.active if e.kind == "sequencing"][0]
    bad.details["variants"].append({"gene": 7})   # details is a plain dict: edited by hand
    bad.details["variants"].append("PIK3CA")
    assert worklist.row(f)["genes"] == ["PIK3CA"]


# ------------------------------------------------------------------------------------ sorts

def sorting_rows():
    return [r("P-10", "II", "2026-01-03", [("a", 1, True)]),
            r("P-9", "IIIA", "2026-01-01", [("b", 3, True)]),
            r("P-2", None, "2026-01-02", [("c", 3, False)]),
            r("P-1", "Stage IV", "2026-01-02", [("d", 2, True), ("e", 2, True)]),
            broken("P-3")]


@pytest.mark.parametrize("by, forward", [
    ("Open alerts", ["P-9", "P-1", "P-10", "P-2", "P-3"]),
    ("Last change", ["P-10", "P-2", "P-1", "P-9", "P-3"]),   # ties keep the order given
    ("Stage", ["P-1", "P-9", "P-10", "P-2", "P-3"]),
    ("ID", ["P-1", "P-2", "P-3", "P-9", "P-10"]),
])
def test_every_sort_both_ways_with_rows_without_the_value_last(by, forward):
    rows = sorting_rows()
    assert ids(worklist.sort_rows(rows, by)) == forward
    flipped = ids(worklist.sort_rows(rows, by, reverse=True))
    missing = {"Open alerts": ["P-3"], "Stage": ["P-2", "P-3"]}.get(by, [])
    have = [i for i in forward if i not in missing]
    if by == "Last change":   # ties (P-2, P-1; P-9, P-3) keep the order given either way
        assert flipped == ["P-9", "P-3", "P-2", "P-1", "P-10"]
    else:
        assert flipped == have[::-1] + missing


def test_an_unknown_sort_is_the_first_and_the_input_is_not_changed():
    rows = sorting_rows()
    before = ids(rows)
    assert worklist.sort_rows(rows, "Risk") == worklist.sort_rows(rows, worklist.SORTS[0])
    assert ids(rows) == before


@pytest.mark.parametrize("stage, rank", [
    ("0", 0), ("I", 1), ("IA", 1), ("IIB", 2), ("IIIC1", 3), ("IV", 4), ("IVB", 4),
    ("Stage II", 2), ("stage iii", 3), ("III (clinical)", 3), ("IIII", None),
    ("Indeterminate", None), ("In situ", None), ("invasive", None), ("Inoperable", None),
    ("not staged", None), (3, None), (None, None)])
def test_stage_rank_reads_a_stated_stage_and_no_ordinary_word(stage, rank):
    assert worklist.stage_rank(stage) == rank


def test_words_that_start_with_i_sort_last_by_stage():
    rows = [r(f"P-{n}", s) for n, s in enumerate(
        ["Indeterminate", "I", "In situ", "invasive", "Inoperable", "IIB"])]
    assert ids(worklist.sort_rows(rows, "Stage")) == ["P-5", "P-1", "P-0", "P-2", "P-3", "P-4"]


# ---------------------------------------------------------------------------------- filters

def filtering_rows():
    return [r("P-1", "II", genes=["PIK3CA"], holds=["labs", "sequencing"],
              alerts=[("a", 2, True)]),
            r("P-2", "III", genes=["TP53", "PIK3CA"], holds=["labs"], kind="local"),
            r("P-3", None, holds=["imaging"], alerts=[("b", 2, False)]),
            broken("P-4")]


@pytest.mark.parametrize("kw, expected", [
    ({}, ["P-1", "P-2", "P-3", "P-4"]),
    ({"query": "pik3ca"}, ["P-1", "P-2"]),
    ({"query": "p-2 tp53"}, ["P-2"]),          # every word
    ({"query": "imaging"}, ["P-3"]),            # a workbench the file holds
    ({"query": "sequencing"}, ["P-1"]),         # by its key
    ({"query": "across"}, []),                  # no row holds crosstest
    ({"query": "labs p-2"}, ["P-2"]),
    ({"query": "x" * 201}, []),                 # too long to search
    ({"query": None}, []),
    ({"stages": ["II"]}, ["P-1"]),
    ({"stages": ["not recorded"]}, ["P-3", "P-4"]),
    ({"genes": ["TP53", "KRAS"]}, ["P-2"]),     # any of them
    ({"holds": ["labs", "sequencing"]}, ["P-1"]),   # every one
    ({"open_only": True}, ["P-1"]),             # a marked alert and an unreadable file are not
    ({"kinds": ["local"]}, ["P-2"]),
    ({"query": "pik3ca", "holds": ["labs"], "kinds": ["synthetic"], "open_only": True},
     ["P-1"]),
    ({"stages": ["III"], "genes": ["KRAS"]}, []),
])
def test_every_filter_alone_and_together(kw, expected):
    assert ids(worklist.filter_rows(filtering_rows(), **kw)) == expected


def test_the_search_matches_a_workbench_by_its_key_and_by_its_title():
    rows = [r("P-1", holds=["crosstest"]), r("P-2", holds=["labs"])]
    assert ids(worklist.filter_rows(rows, query="crosstest")) == ["P-1"]
    assert ids(worklist.filter_rows(rows, query="across tests")) == ["P-1"]


# ---------------------------------------------------------------------------------- address

OPTIONS = {"stages": ["II", "III", "not recorded"], "genes": ["PIK3CA", "TP53"],
           "holds": ["labs", "imaging"]}


def test_the_default_state_has_no_address():
    assert worklist.to_address(worklist.DEFAULTS) == {}
    assert worklist.to_address({}) == {}
    assert worklist.from_address({}, OPTIONS) == worklist.DEFAULTS


def test_the_address_round_trip():
    state = {"query": "open pik3ca", "stages": ["II", "not recorded"], "genes": ["TP53"],
             "holds": ["labs", "imaging"], "kinds": ["synthetic"], "open_only": True,
             "sort": "Stage", "reverse": True}
    address = worklist.to_address(state)
    assert address == {"q": "open pik3ca", "stage": "II,not recorded", "gene": "TP53",
                       "holds": "labs,imaging", "kind": "synthetic", "open": "1",
                       "sort": "stage", "rev": "1"}
    assert worklist.from_address(address, OPTIONS) == state
    assert not set(address) & {"view", "patient"}


@pytest.mark.parametrize("params, key, value", [
    ({"stage": "II,V,<script>"}, "stages", ["II"]),
    ({"gene": "TP53,TP53, KRAS"}, "genes", ["TP53"]),
    ({"holds": "labs,../etc"}, "holds", ["labs"]),
    ({"kind": "synthetic,real"}, "kinds", ["synthetic"]),
    ({"sort": "risk"}, "sort", "Open alerts"),
    ({"sort": "STAGE"}, "sort", "Stage"),
    ({"open": "no"}, "open_only", False),
    ({"rev": "yes"}, "reverse", True),
    ({"q": "x" * 201}, "query", ""),
    ({"q": "  her2  "}, "query", "her2"),
    ({"q": 5}, "query", ""),
    ({"view": "file", "patient": "SYN-A"}, "query", ""),
])
def test_unknown_or_hostile_address_values_are_ignored(params, key, value):
    assert worklist.from_address(params, OPTIONS)[key] == value


def test_a_value_holding_the_separator_or_the_escape_survives_the_round_trip():
    stages = ["IIA, pathological", "50%2C a literal escape", "II"]
    address = worklist.to_address({"stages": stages})
    assert address["stage"].count(",") == 2   # one comma between each value, none inside
    assert worklist.from_address(address, {"stages": stages})["stages"] == stages


def test_an_address_that_is_not_a_mapping_is_the_default():
    assert worklist.from_address(None, None) == worklist.DEFAULTS
    assert worklist.from_address({"stage": "II"}, None)["stages"] == []   # nothing offered


def test_from_address_never_shares_the_defaults_lists():
    state = worklist.from_address({})
    state["stages"].append("II")
    assert worklist.DEFAULTS["stages"] == []


# ------------------------------------------------------------------------------------- seen

def test_changed_since_names_new_versions_and_new_open_alerts():
    before = worklist.seen(r("P-1", alerts=[("a", 2, True), ("b", 1, False)]))
    assert before == {"versions": 1, "open": [["a", "alert a"]]}
    now = r("P-1", versions=3, alerts=[("a", 2, True), ("c", 2, True), ("b", 1, True)])
    assert worklist.changed_since(now, before) == (
        "2 new versions (Labs from CSV); 2 new open alerts")
    same = r("P-1", alerts=[("a", 2, True)])
    assert worklist.changed_since(same, before) == worklist.NO_CHANGE == "no change"
    reworded = r("P-1", alerts=[("a", 2, True)])
    reworded["alerts"][0]["what"] = "alert a, now higher"
    assert worklist.changed_since(reworded, before) == "1 new open alert"
    assert worklist.changed_since(now, None) == worklist.NOT_OPENED
    assert worklist.changed_since(broken("P-1"), before) == "no change"
    for bad in ({"versions": "2", "open": "a"}, {"open": [5, None, [[1]], ["a", {}]]}, {}):
        assert worklist.changed_since(same, bad) in ("no change", "1 new open alert")


def test_changed_since_on_real_rows():
    f = six()[0]
    before = worklist.seen(worklist.row(f))
    g = add_version(f, [lab("2026-03-05", 60)], "Labs from CSV", now=NOW)
    assert worklist.changed_since(worklist.row(g), before).startswith(
        "1 new version (Labs from CSV)")
