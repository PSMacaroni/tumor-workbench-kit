"""A radiology report as text or PDF: one imaging entry with the read its sentences state
(progression, response or stable, and the distant sites named new). Negated and hedged clauses
are set aside with the reason. Only the report's own words, observed; nothing is inferred from
them. Adapted from MuFFLe++ ``imaging_read`` and ``imaging_test``.
"""

from __future__ import annotations

import os
import re

from tumorkit.intake import Adapter, Result, refused, register, resolve_when
from tumorkit.intake.document import pages_note, text_of
from tumorkit.intake.facts import HEDGE, clauses, stated
from tumorkit.model import Entry

KEY = "imaging_report"
PROGRESSION, RESPONSE, STABLE = "progression", "response", "stable"
READS = [  # the first read stated in a kept clause wins, in this order
    (PROGRESSION, re.compile(r"progressi(?:on|ve disease)|progressed|progressing", re.I)),
    (RESPONSE, re.compile(r"(?:partial|complete) response|responding|decrease[ds]? in size|"
                          r"interval decrease|smaller", re.I)),
    (STABLE, re.compile(r"stable|unchanged|no (?:significant |interval )?change", re.I)),
]
# Distant metastatic sites only: the primary organ, skin, chest wall and nodes are local or regional
SITE_WORDS = {"bone": "Bone", "osseous": "Bone", "skeletal": "Bone", "bony": "Bone",
              "vertebra": "Bone", "vertebrae": "Bone", "vertebral": "Bone", "lytic": "Bone",
              "osteolytic": "Bone", "blastic": "Bone", "osteoblastic": "Bone",
              "liver": "Liver", "hepatic": "Liver", "lung": "Lung", "pulmonary": "Lung",
              "brain": "Brain", "cerebral": "Brain", "intracranial": "Brain",
              "pleura": "Pleura", "pleural": "Pleura", "adrenal": "Adrenal",
              "peritoneum": "Peritoneum", "peritoneal": "Peritoneum"}
LESION = r"(?:lesions?|metasta(?:ses|sis|tic deposits?)|deposits?|nodules?|masses|mass|foci|focus)"
NEW_SITE = [  # "new 1.2 cm hepatic lesions"; "new (lytic) lesions in the right lobe of the liver"
    re.compile(rf"\bnew\s+((?:[\w.-]+\s+){{1,4}}?){LESION}\b", re.I),
    re.compile(rf"\bnew\s+(?:[\w.-]+\s+){{0,3}}?{LESION}\s+(?:in|within|involving)\s+"
               # each word taken whole ((?![\w-])), so a long word cannot be split many ways
               r"((?:(?!and\b|with\b)[\w-]+(?![\w-])\s*){1,6})", re.I)]
EXAMPLE = b"""Synthetic example, written by hand; not a real patient's report.

CT chest, abdomen and pelvis with contrast.
Comparison: prior CT.
Interval development of new 1.4 cm hepatic lesions, consistent with progression.
Stable sclerotic osseous metastases. No pleural effusion.
"""


def imaging_read(text: str, site_words: dict[str, str] = SITE_WORDS) -> dict:
    """``{status, new_sites, set_aside}``: ``status`` is progression, response or stable (the
    first stated in that order) or None; ``new_sites`` the distant sites a clause names new;
    ``set_aside`` the negated and hedged clauses, ``{clause, why}``."""
    reads, sites, aside = set(), [], []
    for clause in clauses(text):
        hedged = HEDGE.search(clause) is not None
        for read, rx in READS:
            for m in rx.finditer(clause):
                why = stated(clause, m, hedged)
                if why:
                    aside.append({"clause": clause, "why": f"{why}: {m.group().lower()}"})
                else:
                    reads.add(read)
        for rx in NEW_SITE:
            for m in rx.finditer(clause):
                named = [s for w, s in site_words.items()
                         if re.search(rf"\b{w}\b", m.group(1), re.I)]
                why = stated(clause, m, hedged)
                if named and why:
                    aside.append({"clause": clause, "why": f"{why}: {m.group().strip().lower()}"})
                elif named:
                    sites += [s for s in named if s not in sites]
    status = next((r for r, _ in READS if r in reads), None)
    return {"status": status, "new_sites": sites,
            "set_aside": list({a["clause"] + a["why"]: a for a in aside}.values())}


def read(data, *, filename="", file=None, date=None, day=None, month=None, title="") -> Result:
    """One imaging entry with the read the report states, or the reason the file is refused."""
    try:
        when = resolve_when(file, date=date, day=day, month=month)
        text, pages = text_of(data, filename)
    except ValueError as err:
        return refused(filename, str(err))
    if not text:
        return refused(filename, "the PDF has no text layer: import it as a document to keep it "
                                 "for a reader")
    r = imaging_read(text)
    result = ("no overall read stated" if r["status"] is None else f"read as {r['status']}") + (
        f"; new {', '.join(s.lower() for s in r['new_sites'])} named" if r["new_sites"] else "")
    base = os.path.basename(filename)
    return Result(entries=[Entry(
        kind="imaging", name=title or "Imaging report", result=result, date=when,
        workbench="imaging", source=f"{KEY}: {base}" if base else KEY,
        details={"modality": None, "body_part": None, "description": title or None, "text": text,
                 "read": r, "header": None, "attachment": None})], notes=pages_note(pages))


def _accepts(filename: str, head: bytes) -> bool:
    return filename.lower().endswith((".pdf", ".txt", ".md")) or head.startswith(b"%PDF-")


ADAPTER = register(Adapter(
    KEY, "Imaging report (text or PDF)", _accepts, read, example=EXAMPLE,
    example_name="imaging.txt", needs="pypdf",
    about="the read the report's sentences state (progression, response or stable; new distant "
          "sites); negated and hedged sentences set aside (pypdf reads PDFs)"))
