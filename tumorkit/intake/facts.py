"""Facts a report states, found by named patterns: a general set (tumor size, grade, stage,
margins, lymph nodes, lymphovascular invasion) and one set per cancer, keyed by its name. A rule
is ``(name, pattern, value)`` with ``value(match) -> str | None``. A negated or hedged sentence
states nothing (``stated``). Adapted from MuFFLe++ ``workbench/documents.py`` and
``imports.stated``. A rule match is not a pathologist's read: each fact keeps its sentence.
"""

from __future__ import annotations

import re

NEGATION = re.compile(r"\b(?:no|not|without|negative for|free of|absence of|resolved|"
                      r"rule[ds]? out)\b", re.I)
NEGATED_AFTER = re.compile(r"\b(?:not (?:seen|identified|present|demonstrated|evident)|absent|"
                           r"ruled out|excluded)\b", re.I)
HEDGE = re.compile(r"\b(?:possible|possibly|probable|probably|may(?!\s*\d)|might|could|"
                   r"cannot be excluded|cannot exclude|suspicious|suspected|concerning for|"
                   r"equivocal|indeterminate|questionable|likely|suggest\w*|versus|vs)\b|\?", re.I)
CLAUSE = re.compile(r"(?<=[.!;])\s+|\n+|\bbut\b|\bhowever\b|\balthough\b|\bexcept\b", re.I)


def stated(clause: str, m: re.Match) -> str | None:
    """Why a match in a clause does not count (negated or hedged), or None when it is stated."""
    if NEGATION.search(clause[: m.start()]) or NEGATED_AFTER.search(clause[m.end():]):
        return "negated"
    return "hedged" if HEDGE.search(clause) else None


def clauses(text: str) -> list[str]:
    return [c.strip() for c in CLAUSE.split(text) if c and c.strip()]


def _rx(pattern: str) -> re.Pattern:
    return re.compile(pattern, re.I)


_N = r"(\d+(?:\.\d+)?)"
_ROMAN = {"I": "1", "II": "2", "III": "3", "IV": "4"}
_DIFF = {"well": "1", "moderately": "2", "poorly": "3"}
_LVI = {"present": "present", "identified": "present", "seen": "present", "positive": "present",
        "absent": "absent", "not identified": "absent", "not seen": "absent",
        "negative": "absent"}
_KN = _rx(r"\b(\d{1,3})\s*(?:/|of)\s*(\d{1,3})\s+(?:\w+\s+)?(?:lymph\s+)?nodes?\b")


def _grade(m):
    return _DIFF.get((m.group(1) or "").lower()) or _ROMAN.get((m.group(2) or "").upper(),
                                                               m.group(2))


def _margins(m):
    v = " ".join(m.group(1).lower().split())
    return ("negative" if v in ("free", "clear", "uninvolved", "not involved")
            else "positive" if v == "involved" else v)


def _lvi(m):
    return "absent" if m.group(1) else _LVI.get(" ".join((m.group(2) or "").lower().split()))


def _kn(i):
    return lambda m: m.group(i) if int(m.group(1)) <= int(m.group(2)) else None


def _group(m):
    return m.group(1).lower()


def _pct(m):
    return f"{float(m.group(1)):g}%"


_ER = r"\b(?:ER|o?estrogen\s+receptors?)\b"
_PR = r"\b(?:PR|PgR|progesterone\s+receptors?)\b"
_HER2 = r"\b(?:HER[- ]?2(?:\s*/?\s*neu)?|ERBB2|c-?erbB-?2)\b"
# "equivocal" is not read: HEDGE sets aside any sentence that holds it
_STATUS = r"(?:\s+status)?\s*(?:is\s+)?[:\-]?\s*(positive|negative)\b"
_PERCENT = r"[^.;%]{0,40}?(\d{1,3}(?:\.\d+)?)\s*%"

RULES: dict[str, list] = {
    "general": [
        ("Tumor size", _rx(r"\b(?:tumou?r\s+size|size\s+of\s+(?:the\s+)?(?:invasive\s+)?"
                           r"(?:tumou?r|carcinoma)|(?:greatest|maximum|largest)\s+dimension|"
                           r"tumou?r\s+measures)[^0-9.]{0,40}?" + _N + r"\s*(?:x\s*\d+(?:\.\d+)?"
                           r"\s*){0,2}(cm|mm)\b"),
         lambda m: f"{float(m.group(1)):g} {m.group(2).lower()}"),
        ("Grade", _rx(r"\b(well|moderately|poorly)[\s-]+differentiated\b|"
                      r"\bgrade\s*[:=]?\s*(?:G\s*)?(IV|III|II|I|[1-4])\b"), _grade),
        ("pT", re.compile(r"(?<![A-Za-z])(y?p)T\s?(is|[0-4xX])(mi|[a-d])?\b"),  # case kept
         lambda m: f"{m.group(1)}T{m.group(2).replace('x', 'X')}{m.group(3) or ''}"),
        ("pN", re.compile(r"(?<![A-Za-z])(y?p)N\s?([0-3xX])(mi|[a-c])?\b"),
         lambda m: f"{m.group(1)}N{m.group(2).upper()}{m.group(3) or ''}"),
        ("Stage", _rx(r"\b(?:ajcc\s+)?(?:pathologic(?:al)?\s+|clinical\s+|prognostic\s+)?stage"
                      r"(?:\s+group(?:ing)?)?\s*[:=]?\s*(0|IV|I{1,3}|[1-4])([ABC])?\b"),
         lambda m: "Stage " + {"1": "I", "2": "II", "3": "III", "4": "IV"}.get(
             m.group(1).upper(), m.group(1).upper()) + (m.group(2) or "").upper()),
        ("Margins", _rx(r"\bmargins?(?:\s+status)?\s*(?:are|is)?\s*[:\-]?\s*(?:all\s+)?"
                        r"(negative|positive|close|free|clear|uninvolved|involved|"
                        r"not\s+involved)\b"), _margins),
        ("Lymph nodes positive", _rx(r"\b(?:(?:lymph\s+)?nodes?\s+(?:positive|involved)|positive"
                                     r"\s+(?:lymph\s+)?nodes?)\s*[:=]?\s*(\d{1,3})\b(?!\s*/)"),
         lambda m: m.group(1)),
        ("Lymph nodes examined", _rx(r"\b(?:lymph\s+)?nodes?\s+(?:examined|removed|retrieved)"
                                     r"\s*[:=]?\s*(\d{1,3})\b(?!\s*/)"), lambda m: m.group(1)),
        ("Lymph nodes positive", _KN, _kn(1)),
        ("Lymph nodes examined", _KN, _kn(2)),
        ("Lymphovascular invasion", _rx(
            r"\b(no\s+(?:evidence\s+of\s+)?)?(?:lympho-?vascular|lymph-?vascular|angiolymphatic)"
            r"(?:\s+space)?\s+invasion\s*(?:is\s+)?[:\-\s]*(present|absent|not\s+identified|"
            r"identified|not\s+seen|seen|negative|positive)?"), _lvi),
    ],
    "breast": [  # the receptor patterns of MuFFLe++, simplified to a status word after the name
        ("ER", _rx(_ER + _STATUS), _group),
        ("ER %", _rx(_ER + _PERCENT), _pct),
        ("PR", _rx(_PR + _STATUS), _group),
        ("PR %", _rx(_PR + _PERCENT), _pct),
        ("HER2", _rx(_HER2 + _STATUS), _group),
        ("HER2 IHC", _rx(_HER2 + r"[^.;]{0,40}?\b([0-3])\s*\+"), lambda m: f"{m.group(1)}+"),
        ("Ki-67", _rx(r"\b(?:Ki-?67|MIB-?1)\b(?:\s+(?:proliferation\s+)?index)?\s*[:=]?\s*"
                      r"(\d{1,3}(?:\.\d+)?)\s*%"), _pct),
    ],
}


def find(text: str, cancer: str | None = None) -> list[dict]:
    """The facts ``text`` states, in reading order, by the general rules and ``cancer``'s:
    ``{name, value, sentence}``, the first sentence that states each (name, value)."""
    key = str(cancer or "").strip().lower()
    rules = RULES["general"] + (RULES.get(key, []) if key != "general" else [])
    out, seen = [], set()
    for clause in clauses(text):
        for name, rx, value in rules:
            for m in rx.finditer(clause):
                v = value(m)
                if v and (name, v) not in seen and stated(clause, m) is None:
                    seen.add((name, v))
                    out.append({"name": name, "value": v, "sentence": clause})
    return out
