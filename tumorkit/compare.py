"""Two versions of a file side by side (docs/worklist.md): ``timeline.diff`` plus the workbench
summaries that changed, the alerts reworded rather than raised or cleared, the changed words of
each changed finding, counts, and one line that says it all.

A comparison is the difference between two snapshots of the record, not a trend: nothing here
forecasts what comes next or estimates anything new.

Adapted from MuFFLe++ src/muffle/version_diff.py (``diff``, ``_cards``, ``_queue``'s rewording
match, ``summary_line``, ``version_delta_line``; MIT). Its risk delta and summary note are left
out: the kit has no risk model and stores no note.
"""

from __future__ import annotations

from tumorkit import overview, timeline
from tumorkit.model import PatientFile, count

SNAPSHOT = ("A comparison is the difference between two snapshots of the record, not a trend: "
            "nothing here forecasts what comes next.")
WHOLE_BELOW = 0.6  # timeline.similarity: below this a word diff reads worse than both texts
_SAID = (("entries_added", "entry", "entries", "added"),
         ("entries_withdrawn", "entry", "entries", "withdrawn"),
         ("findings_added", "finding", "findings", "new"),
         ("findings_changed", "finding", "findings", "changed"),
         ("findings_removed", "finding", "findings", "gone"),
         ("alerts_raised", "alert", "alerts", "raised"),
         ("alerts_reworded", "alert", "alerts", "reworded"),
         ("alerts_cleared", "alert", "alerts", "cleared"),
         ("cards_changed", "workbench summary", "workbench summaries", "changed"),
         ("profile_changed", "profile field", "profile fields", "changed"))


def _words(before: str, after: str) -> dict:
    """The changed words of two texts, or both whole when they share too little."""
    return {"inline": timeline.inline(before, after),
            "whole": timeline.similarity(before, after) < WHOLE_BELOW}


def _card_text(c: dict) -> str:
    return " ".join([str(c.get("headline") or ""), *map(str, c.get("lines") or ())]).strip()


def _cards(fa: PatientFile, fb: PatientFile) -> list[dict]:
    """The workbench summaries whose headline, lines or count differ."""
    before = {c["key"]: c for c in overview.cards(fa)}
    out = []
    for c in overview.cards(fb):
        x = before.get(c["key"])
        if x is None or (x["headline"], x["lines"], x["count"]) == (
                c["headline"], c["lines"], c["count"]):
            continue
        out.append({"key": c["key"], "title": c["title"], "before": _card_text(x),
                    "after": _card_text(c), "count_before": x["count"], "count_after": c["count"],
                    **_words(_card_text(x), _card_text(c))})
    return out


def _reworded(fa: PatientFile, fb: PatientFile, raised: list, cleared: list):
    """(reworded, raised, cleared). An alert with the same key in both versions and other words
    is reworded; so is a lone alert without a key cleared and a lone one raised by the same rule
    for the same workbench and entry (its id is its words, so ``timeline.diff`` sees two)."""
    a_keyed = {x.key: x for x in timeline.all_alerts(fa) if x.key}
    out = [{"before": a_keyed[y.key], "after": y, **_words(a_keyed[y.key].what, y.what)}
           for y in timeline.all_alerts(fb)
           if y.key and y.key in a_keyed and a_keyed[y.key].what != y.what]
    raised, cleared = list(raised), list(cleared)
    for y in [y for y in raised if not y.key]:
        same = [x for x in cleared if not x.key and (x.rule, x.opens) == (y.rule, y.opens)]
        news = [n for n in raised if not n.key and (n.rule, n.opens) == (y.rule, y.opens)]
        if len(same) == 1 and news == [y]:
            out.append({"before": same[0], "after": y, **_words(same[0].what, y.what)})
            raised.remove(y)
            cleared.remove(same[0])
    return out, raised, cleared


def compare(file: PatientFile, a: int, b: int) -> dict:
    """What differs between versions ``a`` and ``b``, older first whatever the order given:
    ``timeline.diff``'s keys (raised and cleared without the alerts reworded), plus
    ``cards_changed`` (workbench summaries: key, title, before, after, inline, whole),
    ``alerts_reworded`` (before, after, inline, whole), each of ``findings_changed`` with
    ``inline`` and ``whole`` (show both texts whole when true), ``counts`` and ``snapshot``.
    Raises ValueError for a version the file does not have, as ``file.at`` does."""
    d = timeline.diff(file, a, b)
    fa, fb = file.at(d["a"]), file.at(d["b"])
    same = d["a"] == d["b"]
    reworded, raised, cleared = (([], [], []) if same else
                                 _reworded(fa, fb, d["alerts_raised"], d["alerts_cleared"]))
    d.update(alerts_raised=raised, alerts_cleared=cleared, alerts_reworded=reworded,
             cards_changed=[] if same else _cards(fa, fb), snapshot=SNAPSHOT,
             findings_changed=[{**c, **_words(c["before"].text, c["after"].text)}
                               for c in d["findings_changed"]])
    d["counts"] = {k: len(d[k]) for k, *_ in _SAID}
    return d


def summary_line(d: dict) -> str:
    """One sentence for a comparison: "Version 2 to 3: 1 entry added, 1 alert reworded."."""
    said = ", ".join(f"{count(d['counts'][k], one, many)} {verb}"
                     for k, one, many, verb in _SAID if d["counts"][k])
    return f"Version {d['a']} to {d['b']}: {said or 'no change'}."


def delta_line(file: PatientFile, n: int) -> str:
    """What version ``n`` changed since the one before, in one sentence; "" for a version the
    file does not have."""
    if isinstance(n, bool) or not isinstance(n, int) or not 1 <= n <= len(file.versions):
        return ""
    if n == 1:
        return "The first version: nothing earlier to compare it with."
    said = summary_line(compare(file, n - 1, n)).split(": ", 1)[1]
    return f"Since version {n - 1}: {said}"
