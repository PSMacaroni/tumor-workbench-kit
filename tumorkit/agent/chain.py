"""The evidence chain: each sentence of a note linked to the items of the tool results it cites
(entries, findings, alerts, profile fields, versions), with each item's evidence label. The
labels are those of what a sentence cites, not a label of the sentence itself. Deterministic.

A sentence's anchors are what ``grounding`` looks up, less bare numbers (too common to point at
one item): its dates, names, numbers with a unit, quoted values and links. An item is linked when
it holds one of them; when some item holds two or more, only the items that hold two or more are
kept; and when the sentence has anything besides dates, an item must hold one of those too. So a
date shared by six lab values does not link all six. A hypothesis that quotes an observation (a
resistance route that names the variant seen) is linked like any other item, with its own label:
``note`` checks a sentence's own label against the labels linked here, so none is left out. The
refs are listed observed first, then model inferences, then hypotheses. Adapted from MuFFLe++
``src/muffle/report/evidence_chain.py``.
"""

from __future__ import annotations

from tumorkit.agent import grounding as g
from tumorkit.model import HYPOTHESIS, INFERENCE, OBSERVED

_RANK = {OBSERVED: 0, INFERENCE: 1, HYPOTHESIS: 2}


def link(note_text: str, tool_results) -> list[dict]:
    """Per sentence: ``refs`` (each ``{"ref", "evidence", "tool"}``, observed first) and
    ``entries`` (the entry ids those refs rest on)."""
    items = g.items(tool_results)
    out = []
    for s in g.sentences(note_text):
        a = g.anchors(s.translate(g.HYPHENS))
        only_dates = not (a["names"] or a["numbers"] or a["quotes"] or a["links"])
        scored = [(*it.score(a), it) for it in items]
        best = max((n for n, _, _ in scored), default=0)
        keep = sorted((it for n, specific, it in scored
                       if n > 0 and n >= min(2, best) and (specific or only_dates)),
                      key=lambda it: _RANK.get(it.evidence, 3))  # stable within a label
        out.append({"sentence": s,
                    "refs": [{"ref": it.ref, "evidence": it.evidence, "tool": it.tool}
                             for it in keep],
                    "entries": list(dict.fromkeys(i for it in keep for i in it.entries))})
    return out
