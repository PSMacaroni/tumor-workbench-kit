"""The timeline of a file: its entries in date order, and what changed between two versions.

The report at version ``n`` is every workbench run on ``file.at(n)``, so comparing two versions
is running them twice and matching findings by ``key`` and alerts by ``key`` (or by
``(what, rule, opens)`` for an alert without one).
"""

from __future__ import annotations

import difflib
import re

from tumorkit import workbench
from tumorkit.model import REFERENCE_KINDS, PatientFile, by_date, count, day_of

TEST_KINDS = ("lab", "sequencing", "pathology", "imaging", "document", "omics")
_SENTENCE = re.compile(r"(?<=[.!?])\s+(?=[A-Z0-9(])")


def lane(kind: str) -> str:
    if kind in TEST_KINDS:
        return "Tests"
    return "Treatment" if kind == "treatment" else "Events"


def events(file: PatientFile, include_withdrawn: bool = False) -> list[dict]:
    """One row per entry for a timeline chart, in date order. Reference material (saved
    evidence) is not an event in the patient's course and is left out."""
    gone = {i for v in file.versions for i in v.withdrawn}
    rows = file.entries if include_withdrawn else file.active
    rows = [e for e in rows if e.kind not in REFERENCE_KINDS]
    return [{"date": e.date, "day": day_of(file, e.date), "lane": lane(e.kind), "kind": e.kind,
             "name": e.name, "result": e.result, "entry_id": e.id,
             "version": file.version_of(e.id), "end_date": e.end_date, "withdrawn": e.id in gone}
            for e in by_date(rows)]


def all_findings(file: PatientFile) -> list:
    """Every registered workbench's findings, in ``WORKBENCHES`` order."""
    return [f for wb in workbench.load_all().values() for f in wb.findings(file)]


def all_alerts(file: PatientFile) -> list:
    """Every registered workbench's alerts, in ``WORKBENCHES`` order."""
    return [a for wb in workbench.load_all().values() for a in wb.alerts(file)]


def _number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _changed(before, after) -> dict:
    x, y = before.detail.get("value"), after.detail.get("value")
    delta = y - x if _number(x) and _number(y) else None
    spread = [u for u in (before.detail.get("uncertainty"), after.detail.get("uncertainty"))
              if _number(u)]
    beyond = abs(delta) > max(spread) if delta is not None and spread else None
    return {"before": before, "after": after, "delta": delta, "beyond_uncertainty": beyond}


def _alert_id(x):
    return x.key or (x.what, x.rule, x.opens)


def diff(file: PatientFile, a: int, b: int) -> dict:
    """What changed between two versions of a file, always forward in time: whatever order the
    caller gives, ``"a"`` is the older version and ``"b"`` the newer."""
    a, b = sorted((a, b))
    fa, fb = file.at(a), file.at(b)
    active_b, in_a = {e.id for e in fb.active}, {e.id for e in fa.entries}
    find_a = {f.key: f for f in all_findings(fa)}
    find_b = {f.key: f for f in all_findings(fb)}
    alerts_a = {_alert_id(x): x for x in all_alerts(fa)}
    alerts_b = {_alert_id(x): x for x in all_alerts(fb)}
    pa, pb = fa.profile, fb.profile
    return {
        "a": a, "b": b,
        "entries_added": [e for e in fb.active if e.id not in in_a],
        "entries_withdrawn": [e for e in fa.active if e.id not in active_b],
        "findings_added": [f for k, f in find_b.items() if k not in find_a],
        "findings_removed": [f for k, f in find_a.items() if k not in find_b],
        "findings_changed": [_changed(find_a[k], f) for k, f in find_b.items()
                             if k in find_a and find_a[k] != f],
        "alerts_raised": [x for k, x in alerts_b.items() if k not in alerts_a],
        "alerts_cleared": [x for k, x in alerts_a.items() if k not in alerts_b],
        "profile_changed": {k: {"before": pa.get(k), "after": pb.get(k)}
                            for k in sorted(pa.keys() | pb.keys()) if pa.get(k) != pb.get(k)},
    }


_SAID = (("entries_added", "entry", "entries", "added"),
         ("entries_withdrawn", "entry", "entries", "withdrawn"),
         ("findings_added", "finding", "findings", "new"),
         ("findings_changed", "finding", "findings", "changed"),
         ("findings_removed", "finding", "findings", "gone"),
         ("alerts_raised", "alert", "alerts", "raised"),
         ("alerts_cleared", "alert", "alerts", "cleared"),
         ("profile_changed", "profile field", "profile fields", "changed"))


def summary_line(d: dict) -> str:
    """One sentence a person reads for a diff."""
    said = ", ".join(f"{count(len(d[k]), one, many)} {verb}"
                     for k, one, many, verb in _SAID if d[k])
    return f"Version {d['a']} to {d['b']}: {said or 'no change'}."


# sentences, similarity and inline adapted from MuFFLe++ src/muffle/version_diff.py


def sentences(text: str) -> list[str]:
    """A text split into sentences."""
    return [s.strip() for s in _SENTENCE.split(text or "") if s.strip()]


def similarity(before: str, after: str) -> float:
    """How much of two texts is the same, word by word (0 to 1): below about 0.6 a word-level
    diff reads worse than the two texts whole."""
    x, y = re.findall(r"\S+|\s+", before or ""), re.findall(r"\S+|\s+", after or "")
    return difflib.SequenceMatcher(a=x, b=y, autojunk=False).ratio()


def inline(before: str, after: str, keep: int = 36) -> list[tuple[str, str]]:
    """A word-level diff of two texts as segments ("same" | "added" | "removed", text). An
    unchanged run longer than ``2 * keep`` characters keeps ``keep`` at each end around "…"
    (only its end before the first change, its start after the last)."""
    x, y = re.findall(r"\S+|\s+", before or ""), re.findall(r"\S+|\s+", after or "")
    ops: list[tuple] = []
    for op in difflib.SequenceMatcher(a=x, b=y, autojunk=False).get_opcodes():
        gap = "".join(x[ops[-1][1]:ops[-1][2]]) if ops else ""
        if op[0] != "equal" and len(ops) > 1 and ops[-2][0] != "equal" and gap.isspace():
            # two changes one space apart read as one
            ops[-2:] = [("replace", ops[-2][1], op[2], ops[-2][3], op[4])]
        else:
            ops.append(op)
    out: list[tuple[str, str]] = []
    for n, (op, i1, i2, j1, j2) in enumerate(ops):
        if op == "equal":
            text = "".join(x[i1:i2])
            if len(text) > 2 * keep:
                core = text.strip()
                lead, trail = text[: len(text) - len(text.lstrip())], text[len(text.rstrip()):]
                head, tail = core[:keep].rsplit(" ", 1)[0], core[-keep:].split(" ", 1)[-1]
                text = ("… " + tail + trail if n == 0 else lead + head + " …"
                        if n == len(ops) - 1 else lead + head + " … " + tail + trail)
            out.append(("same", text))
            continue
        if i2 > i1:
            out.append(("removed", "".join(x[i1:i2])))
        if j2 > j1:
            out.append(("added", "".join(y[j1:j2])))
    return out
