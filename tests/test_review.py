"""Review marks: the ledger beside the patient files (tumorkit/review.py)."""

from __future__ import annotations

import json

import pytest

from tumorkit import review, timeline
from tumorkit.model import OBSERVED, Alert, Entry, Finding, add_version, new_file
from tumorkit.review import Ledger, Mark
from tumorkit.store import Store

AT = "2026-11-16T10:00:00+00:00"


def mark(**kw) -> Mark:
    base = {"file_id": "P-0001", "key": "labs:CEA:latest", "what": "finding",
            "verdict": "agree", "at": AT, "version": 1, "workbench": "labs",
            "text": "CEA 4.1 ng/mL"}
    return Mark(**{**base, **kw})


def test_add_and_read_back(tmp_path):
    ledger = Ledger(tmp_path)
    stored = ledger.add(mark(note="fits the record", by="ab"))
    assert ledger.marks("P-0001") == [stored]
    assert stored.note == "fits the record" and stored.by == "ab"
    assert ledger.ids() == ["P-0001"]
    assert ledger.marks("P-0002") == [] and ledger.current("P-0002") == {}


def test_two_appends_in_a_row_keep_both_and_the_latest_wins(tmp_path):
    ledger = Ledger(tmp_path)
    ledger.add(mark(verdict="agree"))
    ledger.add(mark(verdict="disagree", at="2026-11-16T10:05:00+00:00"))
    assert [m.verdict for m in ledger.marks("P-0001")] == ["agree", "disagree"]
    assert ledger.current("P-0001")["labs:CEA:latest"].verdict == "disagree"
    assert len((tmp_path / "reviews" / "P-0001.jsonl").read_text("utf-8").splitlines()) == 2


def test_a_withdrawal_appends_and_erases_nothing(tmp_path):
    ledger = Ledger(tmp_path)
    ledger.add(mark(verdict="disagree", note="wrong unit"))
    w = ledger.withdraw("P-0001", "labs:CEA:latest", by="ab")
    assert w.verdict == "withdrawn" and w.by == "ab" and w.text == "CEA 4.1 ng/mL"
    assert [m.verdict for m in ledger.marks("P-0001")] == ["disagree", "withdrawn"]
    assert ledger.current("P-0001") == {}
    for key in ("labs:CEA:latest", ["a list"]):
        with pytest.raises(ValueError, match="no mark to withdraw"):
            ledger.withdraw("P-0001", key)


@pytest.mark.parametrize("field, value", [
    ("verdict", "maybe"), ("what", "entry"), ("key", ""), ("at", "yesterday"),
    ("version", 0), ("version", True), ("note", 3), ("note", "x" * 2001), ("by", None),
    ("key", "k" * 301)])
def test_a_bad_mark_is_refused_naming_the_field(tmp_path, field, value):
    with pytest.raises(ValueError, match=f"^{field}:"):
        Ledger(tmp_path).add(mark(**{field: value}))
    assert not (tmp_path / "reviews").exists()


@pytest.mark.parametrize("file_id", ["../P-0001", "a/b", "a\\b", "..", "", ".hidden", None])
def test_a_hostile_file_id_is_refused(tmp_path, file_id):
    ledger = Ledger(tmp_path)
    with pytest.raises(ValueError, match="file_id"):
        ledger.add(mark(file_id=file_id))
    with pytest.raises(ValueError, match="file_id"):
        ledger.marks(file_id)
    assert list(tmp_path.rglob("*")) == []


def test_a_damaged_line_is_skipped_and_counted(tmp_path):
    ledger = Ledger(tmp_path)
    ledger.add(mark(verdict="agree"))
    path = tmp_path / "reviews" / "P-0001.jsonl"
    first = json.loads(path.read_text("utf-8").splitlines()[0])  # read before the damage goes in
    with path.open("ab") as f:
        f.write(b'{"not": "a mark"}\n[1, 2]\n\xff\xfe\n' + b"[" * 100_000 + b"\n")
        f.write(json.dumps({**first, "file_id": "P-0002"}).encode() + b"\n")
        f.write(b'{"file_id": "P-0001", "key": "cut sh')  # a crash in the middle of a write
    ledger.add(mark(verdict="unsure"))
    assert [m.verdict for m in ledger.marks("P-0001")] == ["agree", "unsure"]
    assert ledger.problems() == {"P-0001": "6 damaged lines skipped"}  # nested: RecursionError
    assert ledger.current("P-0001")["labs:CEA:latest"].verdict == "unsure"


def test_a_note_with_newlines_quotes_and_markup_comes_back_unchanged(tmp_path):
    note = 'Line one\nline "two" <b>bold</b> *x* [link](http://x) `code`\n\n# heading \\ end'
    ledger = Ledger(tmp_path)
    ledger.add(mark(note=note))
    assert ledger.marks("P-0001")[0].note == note


def test_the_text_is_cut_to_300_characters(tmp_path):
    assert len(Ledger(tmp_path).add(mark(text="y" * 400)).text) == 300


def test_the_reviews_folder_is_not_a_patient_file(tmp_path):
    store = Store(tmp_path)
    store.new("A synthetic file", "breast", kind="synthetic")
    Ledger(store.root).add(mark())
    assert store.ids() == ["P-0001"] and store.problems() == {}


def _fake_workbenches(monkeypatch):
    """One finding and one alert per active entry, so a withdrawal removes them."""
    def findings(file):
        return [Finding(f"fake:{e.id}", e.name, OBSERVED, "fake", (e.id,)) for e in file.active]

    def alerts(file):
        return [Alert(f"{e.name} needs a look", OBSERVED, "fake rule", key=f"fake:{e.id}:a",
                      opens=("fake", e.id)) for e in file.active] + [
            Alert("an alert with no key", OBSERVED, "fake rule")]

    monkeypatch.setattr(timeline, "all_findings", findings)
    monkeypatch.setattr(timeline, "all_alerts", alerts)


def test_status_lists_every_item_with_its_mark_and_the_stale_ones(tmp_path, monkeypatch):
    _fake_workbenches(monkeypatch)
    file = new_file("P-0001", "A synthetic file", "breast", kind="synthetic", now=AT)
    file = add_version(file, [Entry("event", "Biopsy", date="2026-01-02"),
                              Entry("event", "Scan", date="2026-02-03")], now=AT)
    ledger = Ledger(tmp_path)
    ledger.add(mark(key="fake:e0001", workbench="fake", text="Biopsy", version=2))
    ledger.add(mark(key="fake:e0002:a", what="alert", workbench="fake", version=2,
                    verdict="disagree"))
    rows = review.status(file, ledger)
    assert [(r["what"], r["key"], r["stale"]) for r in rows] == [
        ("finding", "fake:e0001", False), ("finding", "fake:e0002", False),
        ("alert", "fake:e0001:a", False), ("alert", "fake:e0002:a", False)]
    assert rows[0]["mark"].verdict == "agree" and rows[1]["mark"] is None
    assert rows[3]["mark"].verdict == "disagree" and rows[3]["workbench"] == "fake"

    newer = add_version(file, withdraw=["e0001"], now=AT)  # the record changed
    rows = review.status(newer, ledger)
    stale = [r for r in rows if r["stale"]]
    assert [(r["key"], r["mark"].verdict, r["item"]) for r in stale] == [
        ("fake:e0001", "agree", None)]
    assert stale[0]["text"] == "Biopsy"
    assert newer.entries == file.entries  # the file is not touched by marking


def test_a_finding_and_an_alert_that_share_a_key_share_its_mark(tmp_path, monkeypatch):
    shared = Finding("labs:CEA:rise:x", "CEA rose", OBSERVED, "labs")
    monkeypatch.setattr(timeline, "all_findings", lambda file: [shared, shared])  # a repeat
    monkeypatch.setattr(timeline, "all_alerts", lambda file: [
        Alert("CEA rose past the rule", OBSERVED, "rule", key="labs:CEA:rise:x", opens=())])
    file = new_file("P-0001", "A synthetic file", "breast", kind="synthetic", now=AT)
    ledger = Ledger(tmp_path)
    ledger.add(mark(key="labs:CEA:rise:x", what="alert", verdict="disagree", workbench=""))
    rows = review.status(file, ledger)
    assert [(r["what"], r["workbench"], r["mark"].verdict, r["stale"]) for r in rows] == [
        ("finding", "labs", "disagree", False), ("alert", "", "disagree", False)]
    assert review.about(rows[1]["item"]) == ("alert", "labs:CEA:rise:x",
                                             "CEA rose past the rule", "")
    ledger.add(mark(key="labs:CEA:rise:x", what="finding", verdict="agree"))
    (row,) = review.summary(ledger.marks("P-0001"))  # one key, counted once
    assert (row["agree"], row["disagree"], row["marks"]) == (1, 0, 1)


def test_a_new_file_after_a_deletion_inherits_no_marks(tmp_path, monkeypatch):
    monkeypatch.setattr(timeline, "all_findings", lambda file: [
        Finding("fake:always", "Found in every file", OBSERVED, "fake")])
    monkeypatch.setattr(timeline, "all_alerts", lambda file: [])
    store = Store(tmp_path)
    old = store.new("A synthetic file", "breast", kind="synthetic")
    ledger = Ledger(store.root)
    ledger.add(mark(file_id=old.id, key="fake:always", workbench="fake"))
    assert review.status(old, ledger)[0]["mark"] is not None
    store.delete(old.id)
    new = store.new("Another synthetic file", "breast", kind="synthetic")
    assert new.id != old.id
    assert [r["mark"] for r in review.status(new, ledger)] == [None]
    assert len(ledger.marks(old.id)) == 1  # the deleted file's marks are kept, not passed on


def _marks(fam: str, verdicts, workbench="labs", file_id="P-0001"):
    return [mark(key=f"{fam}:k{i}", verdict=v, workbench=workbench, file_id=file_id)
            for i, v in enumerate(verdicts)]


def test_summary_counts_and_the_too_few_rule():
    marks = (_marks("labs:CEA", ["agree", "disagree", "disagree", "unsure", "agree"])
             + _marks("seq:TP53", ["disagree"] * 4, workbench="sequencing")
             + _marks("doc:ER", ["agree"] * 5, workbench="documents"))
    rows = review.summary(marks)
    assert [(r["workbench"], r["family"]) for r in rows] == [
        ("labs", "labs:CEA"), ("documents", "doc:ER"), ("sequencing", "seq:TP53")]
    assert rows[0] == {"workbench": "labs", "family": "labs:CEA", "agree": 2, "disagree": 2,
                       "unsure": 1, "marks": 5, "share_disagreed": 0.4}
    assert rows[1]["share_disagreed"] == 0.0
    assert rows[2]["share_disagreed"] == review.TOO_FEW and rows[2]["disagree"] == 4


def test_summary_counts_each_keys_latest_mark_once_and_no_withdrawal():
    first = _marks("labs:CEA", ["disagree"] * 5)
    later = [mark(key=m.key, verdict="agree", workbench="labs") for m in first[:3]]
    gone = [mark(key=first[4].key, verdict="withdrawn", workbench="labs")]
    (row,) = review.summary(first + later + gone)
    assert (row["agree"], row["disagree"], row["marks"]) == (3, 1, 4)
    assert row["share_disagreed"] == review.TOO_FEW
    assert review.summary([]) == []


def test_export_rows_hold_every_field_and_disarm_formulas():
    rows = review.export_rows([mark(note="=HYPERLINK(1)", by="@x"), mark(note="plain")])
    assert list(rows[0]) == ["file_id", "key", "what", "verdict", "note", "by", "at",
                             "version", "workbench", "text"]
    assert rows[0]["note"] == "'=HYPERLINK(1)" and rows[0]["by"] == "'@x"
    assert rows[1]["note"] == "plain" and rows[1]["version"] == 1


def test_a_200000_character_line_is_read_quickly(tmp_path):
    import time

    path = tmp_path / "reviews" / "P-0001.jsonl"
    path.parent.mkdir()
    path.write_text("{" + " " * 200_000 + "\n", encoding="utf-8")
    start = time.perf_counter()
    assert Ledger(tmp_path).marks("P-0001") == []
    assert time.perf_counter() - start < 1
