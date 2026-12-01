"""The tool registry: every tool on both synthetic patients, bad args, an unknown tool, refs that
point at real things, no whole documents, plain JSON."""

import json
from dataclasses import replace

import pytest

from tumorkit import synthetic, timeline
from tumorkit.agent import tools
from tumorkit.model import EVIDENCE, Entry, add_version

FILES = {f.id: f for f in synthetic.build()}
ARGS = {"timeline": {"start": "2025-01-01", "end": "2026-12-31"}, "entry": {"id": "e0003"},
        "findings": {"workbench": "labs"}, "compare_versions": {"a": 1, "b": 3},
        "search": {"text": "CT"}}


def _args(name, file):
    if name == "compare_versions":
        return {"a": 1, "b": len(file.versions)}
    return ARGS.get(name, {})


def _known(file):
    refs = {e.id for e in file.entries} | {f"version:{v.n}" for v in file.versions}
    refs |= {f"profile:{k}" for v in file.versions for k in v.profile}
    for n in range(1, len(file.versions) + 1):
        at = file.at(n)
        refs |= {f.key for f in timeline.all_findings(at)}
        refs |= {a.key for a in timeline.all_alerts(at)}
    return refs


def _items(x):
    if isinstance(x, dict):
        if "ref" in x:
            yield x
        for v in x.values():
            yield from _items(v)
    elif isinstance(x, list):
        for v in x:
            yield from _items(v)


def _strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield k
            yield from _strings(v)
    elif isinstance(x, list):
        for v in x:
            yield from _strings(v)


@pytest.mark.parametrize("name", list(tools.TOOLS))
@pytest.mark.parametrize("pid", list(FILES))
def test_every_tool_runs_on_both_patients(pid, name):
    file = FILES[pid]
    out = tools.call(file, name, _args(name, file))
    assert "error" not in out, out
    assert out["tool"] == name
    json.dumps(out, allow_nan=False)
    known = _known(file)
    assert set(out["refs"]) <= known
    for item in _items(out):
        assert item["evidence"] in EVIDENCE
        assert item["ref"] in known
    assert all(len(s) <= tools.CUT for s in _strings(out))


def test_no_result_holds_a_whole_document():
    file = FILES["SYN-BREAST-001"]
    report = file.entry("e0002").details["text"]
    assert len(report) > tools.CUT
    for name in tools.TOOLS:
        dumped = json.dumps(tools.call(file, name, _args(name, file)))
        assert report not in dumped and report[:200] not in dumped
    entry = tools.call(file, "entry", {"id": "e0002"})["entry"]
    assert "text" not in entry["details"] and "attachment" not in entry["details"]
    assert entry["details"]["facts"][0]["sentence"]  # a fact's own sentence is kept


def test_results_carry_the_labels_of_the_findings():
    out = tools.call(FILES["SYN-BREAST-001"], "findings", {"workbench": "sequencing"})
    keys = {f["ref"]: f for f in out["findings"]}
    assert keys["seq:ESR1:p.Y537S"]["evidence"] == "observed"
    assert keys["seq:ESR1:p.Y537S"]["entry_ids"] == ["e0032"]
    assert "seq:ESR1:p.Y537S" in out["refs"] and "e0032" in out["refs"]


def test_the_timeline_keeps_its_range():
    out = tools.call(FILES["SYN-BREAST-001"], "timeline", {"start": "2026-02-01",
                                                           "end": "2026-02-28"})
    dates = [e["date"] for e in out["entries"]]
    assert dates and all("2026-02-01" <= d <= "2026-02-28" for d in dates)


def test_search_finds_text_and_does_not_echo_it():
    out = tools.call(FILES["SYN-CRC-001"], "search", {"text": "KRAS"})
    assert [m["ref"] for m in out["matches"]] == ["e0010"]
    assert tools.call(FILES["SYN-CRC-001"], "search", {"text": "BRCA9"}) == {
        "tool": "search", "total": 0, "matches": [], "refs": []}


def test_an_evidence_entry_is_a_hypothesis_and_its_statement_is_cut():
    file = add_version(FILES["SYN-BREAST-001"], [Entry(
        kind="evidence", name="ESR1 p.Y537S evidence", details={
            "source": "Synthetic source", "ref": "SYN-1", "statement": "x" * 1000})])
    eid = file.entries[-1].id
    out = tools.call(file, "entry", {"id": eid})["entry"]
    assert out["evidence"] == "hypothesis"
    assert len(out["details"]["statement"]) == tools.CUT


@pytest.mark.parametrize("name, args, said", [
    ("entry", {}, "id: missing"),
    ("entry", {"id": 7}, "id: string is needed"),
    ("entry", {"id": "e9999"}, "no entry"),
    ("entry", {"id": "e0001", "extra": 1}, "not an argument"),
    ("entry", "e0001", "a JSON object"),
    ("compare_versions", {"a": 1, "b": 99}, "versions 1 to"),
    ("compare_versions", {"a": 0, "b": 2}, "at least 1"),
    ("compare_versions", {"a": True, "b": 2}, "integer is needed"),
    ("timeline", {"start": "next week"}, "a date like"),
    ("findings", {"workbench": "astrology"}, "not one of"),
    ("search", {"text": " "}, "at least two"),
    ("search", {"text": "x" * 201}, "at most 200"),
])
def test_bad_args_come_back_as_an_error(name, args, said):
    out = tools.call(FILES["SYN-CRC-001"], name, args)
    assert said in out["error"] and out["refs"] == []


@pytest.mark.parametrize("name", ["read_the_whole_file", None, 42, "x" * 500])
def test_an_unknown_tool_is_an_error(name):
    out = tools.call(FILES["SYN-CRC-001"], name, {})
    assert "unknown tool" in out["error"]
    assert len(out["error"]) < 200


def test_long_keys_are_cut_too():
    file = add_version(FILES["SYN-CRC-001"], [Entry(
        kind="event", name="Synthetic event", date="2026-03-01", details={"k" * 1000: "v"})])
    out = tools.call(file, "entry", {"id": file.entries[-1].id})
    assert all(len(s) <= tools.CUT for s in _strings(out))


def test_one_bad_entry_is_skipped_and_the_others_are_returned():
    file = FILES["SYN-CRC-001"]
    bad = replace(file, entries=tuple(replace(e, date=20250613) if e.id == "e0004" else e
                                      for e in file.entries))
    out = tools.call(bad, "timeline", {})
    assert "error" not in out and out["skipped"] == ["e0004"]
    ids = [e["ref"] for e in out["entries"]]
    assert "e0004" not in ids and len(ids) == len(file.active) - 1
    assert "error" not in tools.call(bad, "search", {"text": "CEA"})


def test_search_does_not_read_a_stored_file_path():
    file = add_version(FILES["SYN-CRC-001"], [Entry(
        kind="document", name="Synthetic scan", date="2026-03-01",
        details={"attachment": "attachments/zebra-notes.pdf", "facts": []})])
    assert tools.call(file, "search", {"text": "zebra"})["total"] == 0


def test_a_hand_edited_entry_does_not_crash_a_tool():
    file = FILES["SYN-CRC-001"]
    bad = replace(file, entries=tuple(replace(e, details="not a dict") if e.id == "e0003" else e
                                      for e in file.entries))
    for name in tools.TOOLS:
        out = tools.call(bad, name, _args(name, bad))
        json.dumps(out, allow_nan=False)


def test_schemas_are_the_common_shape():
    for s in tools.schemas():
        assert set(s) == {"name", "description", "parameters"}
        assert s["parameters"]["type"] == "object"
        json.dumps(s)
