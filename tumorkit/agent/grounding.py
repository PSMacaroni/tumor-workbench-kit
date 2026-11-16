"""Check that a drafted note states only what the tools returned. Deterministic; no model.

A sentence is supported when everything in it that can be checked appears in the tool results:

* numbers, at the precision the note shows (0.04 matches 0.0439), and with their unit when the
  note gives one (38 U/mL needs a 38 written with U/mL, or a value 38 with unit U/mL); signs are
  ignored and ``%`` is the same unit as ``percent``;
* ISO dates, exactly;
* names: a token with letters and digits (ESR1, p.Y537S, pT2, e0025) or in capitals (KRAS, CT),
  exactly as written; a hyphenated token passes when each such part does (HER2-negative);
* quoted values, word for word (any case), and links, as the results give them.

Language that recommends a treatment ("should start", "we recommend", "is indicated") is flagged
whatever the evidence: the kit shows what the record states, it never recommends.

A sentence with nothing checkable in it passes: this checks the facts a sentence names, not its
prose. Adapted from MuFFLe++ ``src/muffle/report/grounding.py``.
"""

from __future__ import annotations

import bisect
import re

from tumorkit.timeline import sentences as _split

_UNIT = (r"%|percent|mmHg|[A-Za-zµμ]{1,6}/[A-Za-z0-9µμ]{1,6}|mm|cm|mg|kg|g|mL|ml|L|Gy|"
         r"days?|weeks?|months?|years?")
NUMBER = re.compile(r"(?<![\w.,])[-+−]?((?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?)"
                    r"(?: ?(" + _UNIT + r")(?![\w/]))?")
DATE = re.compile(r"(?<!\d)\d{4}-\d{2}-\d{2}(?!\d)")
TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9.\-]*[A-Za-z0-9]|[A-Za-z0-9]")
QUOTED = re.compile(r'"([^"\n]{1,300})"|“([^”\n]{1,300})”')
URL = re.compile(r"https?://[^\s)\]>\"'`]+")
RECOMMENDS = re.compile(
    r"\b(?:recommend(?:s|ed|ing)?|advise[sd]?|(?:is|are)\s+(?:indicated|warranted)|"
    r"should\s+(?:start|begin|receive|get|switch|continue|stop|undergo|consider|have|add)|"
    r"should\s+be\s+(?:started|given|treated|offered|switched|considered|stopped)|"
    r"(?:consider|suggest)\s+(?:starting|switching|adding|stopping|treatment|therapy)|"
    r"treatment\s+of\s+choice)\b", re.I)
HYPHENS = str.maketrans("‐‑–", "---")
QUOTE = 40  # characters of the note quoted in what was not found
_BULLET = re.compile(r"^[-*•#>\s]+")


def sentences(text: str) -> list[str]:
    """The note's sentences, line by line, without bullet or heading marks."""
    out = []
    for line in (text or "").splitlines():
        out += _split(_BULLET.sub("", line))
    return out


def unit(u: str | None) -> str | None:
    if u is None:
        return None
    u = u.lower()
    return "percent" if u == "%" else u


def numbers(text: str) -> list[tuple[float, int, str | None, str]]:
    """(value, decimals shown, unit, as written) for each number in ``text`` outside dates."""
    out = []
    for m in NUMBER.finditer(DATE.sub(" ", text)):
        digits = m.group(1).replace(",", "")
        decimals = len(digits.split(".")[1]) if "." in digits else 0
        out.append((float(digits), decimals, unit(m.group(2)), m.group(0).lstrip("+")))
    return out


def named(token: str) -> bool:
    """A name to check: letters and digits together, or capitals (two or more characters)."""
    letters, digits = any(c.isalpha() for c in token), any(c.isdigit() for c in token)
    return (letters and digits) or (len(token) > 1 and token.isupper())


def names(text: str) -> list[str]:
    """The names in ``text`` (outside dates) that must be found."""
    return [t for t in TOKEN.findall(DATE.sub(" ", text)) if named(t)]


def tokens(text: str) -> set[str]:
    """Every token of ``text``, with the parts after a dot too (p.Y537S also gives Y537S)."""
    out = set()
    for t in TOKEN.findall(text):
        out.add(t)
        out.update(t.split("."))
    return out


def quotes(text: str) -> list[str]:
    return [" ".join((a or b).split()).lower() for a, b in QUOTED.findall(text)]


def strings(x) -> list[str]:
    """Every string in a JSON-able object, keys included (numbers are read by ``pairs``)."""
    if isinstance(x, str):
        return [x.translate(HYPHENS)]
    if isinstance(x, dict):
        return [s for k, v in x.items() for s in [*strings(k), *strings(v)]]
    if isinstance(x, (list, tuple)):
        return [s for v in x for s in strings(v)]
    return []


def pairs(x) -> list[tuple[float, str | None]]:
    """(number, unit) for each number in ``x``: written in a string with the unit after it, or
    a dict's ``value`` with its ``unit``. A number with no unit has None."""
    out = []
    if isinstance(x, dict):
        v, u = x.get("value"), x.get("unit")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and isinstance(u, str):
            out.append((abs(float(v)), unit(u.strip()) or None))
        for k, val in x.items():
            out += pairs(k) + pairs(val)
    elif isinstance(x, (list, tuple)):
        for val in x:
            out += pairs(val)
    elif isinstance(x, str):
        out += [(v, u) for v, _, u, _ in numbers(x.translate(HYPHENS))]
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        out.append((abs(float(x)), None))
    return out


class Evidence:
    """What the tool results hold, indexed for the checks."""

    def __init__(self, results):
        texts = strings(results)
        self.dates = {d for s in texts for d in DATE.findall(s)}
        self.tokens = {t for s in texts for t in tokens(s)}
        self.blob = "\n".join(" ".join(s.split()).lower() for s in texts)
        by_unit: dict = {None: []}
        for v, u in pairs(results):
            by_unit[None].append(v)
            if u is not None:
                by_unit.setdefault(u, []).append(v)
        self.numbers = {u: sorted(vs) for u, vs in by_unit.items()}

    def has_number(self, value: float, decimals: int, u: str | None) -> bool:
        known = self.numbers.get(u, [])
        tol = tolerance(decimals)
        i = bisect.bisect_left(known, abs(value) - tol)
        return i < len(known) and known[i] <= abs(value) + tol


def tolerance(decimals: int) -> float:
    """How far a number shown with ``decimals`` decimals may be from the one it rounds."""
    return 0.5 * 10 ** -decimals + 1e-9


def name_found(token: str, known: set[str]) -> bool:
    """A name is found whole, or (hyphenated) each part that is a name is found."""
    if token in known:
        return True
    parts = token.split("-")
    return len(parts) > 1 and all(p in known for p in parts if named(p))


def _missing(sentence: str, ev: Evidence) -> list[str]:
    out = []
    out += [d for d in DATE.findall(sentence) if d not in ev.dates]
    out += [written for v, d, u, written in numbers(sentence) if not ev.has_number(v, d, u)]
    out += [t for t in names(sentence) if not name_found(t, ev.tokens)]
    out += [f'"{q}"' for q in quotes(sentence) if q not in ev.blob]
    out += [u for u in (m.rstrip(".,;:") for m in URL.findall(sentence))
            if u.lower().rstrip("/") not in ev.blob]
    return list(dict.fromkeys(x[:QUOTE] for x in out))


def check(note_text: str, tool_results) -> list[dict]:
    """Per sentence: ``supported``, what the tool results do not hold (``missing``) and any
    recommending language (``recommends``)."""
    ev = Evidence(tool_results)
    out = []
    for s in sentences(note_text):
        text = s.translate(HYPHENS)
        missing = _missing(text, ev)
        recommends = list(dict.fromkeys(m.group(0)[:QUOTE] for m in RECOMMENDS.finditer(text)))
        out.append({"sentence": s, "supported": not missing and not recommends,
                    "missing": missing, "recommends": recommends})
    return out
