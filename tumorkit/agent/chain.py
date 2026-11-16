"""The evidence chain: each sentence of a note linked to the items of the tool results it rests
on (entries, findings, alerts, profile fields, versions), with each item's evidence label, so a
view can show observed, model inference or hypothesis per sentence. Deterministic; no model.

A sentence's anchors are what ``grounding`` checks, less plain numbers (too common to point at
one item): its dates, names, numbers with a unit and quoted values. An item is linked when it
holds one of them; when some item holds two or more, only the items that hold two or more are
kept; and when the sentence has anything besides dates, an item must hold one of those too. So a
date shared by six lab values does not link all six. Adapted from MuFFLe++
``src/muffle/report/evidence_chain.py``.
"""

from __future__ import annotations

from tumorkit.agent import grounding as g
from tumorkit.model import EVIDENCE


def _items(x, tool: str, out: list) -> list:
    """(tool, item) for every dict with a ``ref`` and an evidence label, outermost first."""
    if isinstance(x, dict):
        tool = x.get("tool", tool) if isinstance(x.get("tool"), str) else tool
        if isinstance(x.get("ref"), str) and x.get("evidence") in EVIDENCE:
            out.append((tool, x))
        for v in x.values():
            _items(v, tool, out)
    elif isinstance(x, list):
        for v in x:
            _items(v, tool, out)
    return out


class _Item:
    def __init__(self, tool: str, item: dict):
        texts = g.strings(item)
        self.tool, self.ref, self.evidence = tool, item["ref"], item["evidence"]
        self.entries = [i for i in item.get("entry_ids", []) if isinstance(i, str)]
        self.dates = {d for s in texts for d in g.DATE.findall(s)}
        self.tokens = {t for s in texts for t in g.tokens(s)}
        self.blob = "\n".join(" ".join(s.split()).lower() for s in texts)
        self.pairs = [(v, u) for v, u in g.pairs(item) if u is not None]

    def score(self, dates, names, numbers, quotes) -> tuple[int, int]:
        """(anchors held, anchors held other than dates)."""
        n = sum(g.name_found(t, self.tokens) for t in names) + sum(q in self.blob for q in quotes)
        n += sum(any(u == pu and abs(abs(v) - pv) <= g.tolerance(d) for pv, pu in self.pairs)
                 for v, d, u in numbers)
        return n + len(dates & self.dates), n


def link(note_text: str, tool_results) -> list[dict]:
    """Per sentence: ``refs`` (each ``{"ref", "evidence", "tool"}``) and ``entries`` (the entry
    ids those refs rest on)."""
    items, seen = [], set()
    for tool, item in _items(tool_results, "", []):
        if item["ref"] not in seen:
            seen.add(item["ref"])
            items.append(_Item(tool, item))
    out = []
    for s in g.sentences(note_text):
        text = s.translate(g.HYPHENS)
        anchors = (set(g.DATE.findall(text)), set(g.names(text)),
                   [n[:3] for n in g.numbers(text) if n[2] is not None], g.quotes(text))
        only_dates = not (anchors[1] or anchors[2] or anchors[3])
        scored = [(*it.score(*anchors), it) for it in items]
        best = max((n for n, _, _ in scored), default=0)
        keep = [it for n, specific, it in scored
                if n > 0 and n >= min(2, best) and (specific or only_dates)]
        out.append({"sentence": s,
                    "refs": [{"ref": it.ref, "evidence": it.evidence, "tool": it.tool}
                             for it in keep],
                    "entries": list(dict.fromkeys(i for it in keep for i in it.entries))})
    return out
