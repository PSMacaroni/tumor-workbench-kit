"""Look up every date, number, name, quote and link of a drafted note in what the tools
returned. Deterministic; no model.

A sentence is supported when each of these that it holds is found in the tool results:

* a number with a unit, at the precision the note shows (0.04 matches 0.0439) and with that
  unit (38 U/mL needs a 38 written with U/mL, or a value 38 with unit U/mL); ``%`` is
  ``percent``; signs are ignored;
* a bare number, in a result item (an entry, a finding, an alert...) that also holds another
  of the sentence's anchors, so "grade 3" does not pass because some 3 exists somewhere;
* an ISO date, exactly;
* a name: a token with letters and digits (ESR1, p.Y537S, pT2, e0025) or in capitals (KRAS, CT);
  a hyphenated token passes when each such part does;
* a name with a status word after it or hyphenated to it (HER2-negative, ER positive, KRAS
  wild-type): the name and that word together in one string of the results, or a field and its
  value ({"HER2": "negative"});
* a quoted value, word for word (any case), and a link, as the results give them.

What "supported" does not mean: it does not check what a sentence says about these (a rise
written as a fall, a relation between two facts), drug names in lower case, or prose. A sentence
with none of the above is not checked at all (``checked`` False). Language that recommends a
treatment is caught by a list of phrases, and flagged whatever the evidence.
Adapted from MuFFLe++ ``src/muffle/report/grounding.py``.
"""

from __future__ import annotations

import bisect
import re

from tumorkit.model import EVIDENCE, HYPOTHESIS, INFERENCE, OBSERVED
from tumorkit.timeline import sentences as _split

_UNIT = (r"%|percent|mmHg|[A-Za-zµμ]{1,6}/[A-Za-z0-9µμ]{1,6}|mm|cm|mg|kg|g|mL|ml|L|Gy|"
         r"days?|weeks?|months?|years?")
NUMBER = re.compile(r"(?<![\w.,])[-+−]?((?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?)"
                    r"(?: ?(" + _UNIT + r")(?![\w/]))?")
DATE = re.compile(r"(?<!\d)\d{4}-\d{2}-\d{2}(?!\d)")
TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9.\-]*[A-Za-z0-9]|[A-Za-z0-9]")
_STATUS_WORDS = r"positive|negative|mutant|wild-type|amplified|high|low|present|absent"
STATUS = re.compile(r"(?<![\w.])([A-Za-z0-9][A-Za-z0-9.]*)(?:-|:? |\s+(?:is|was)\s+)"
                    r"(" + _STATUS_WORDS + r")\b", re.I)
_STATUS_VALUE = re.compile(r"\s*(" + _STATUS_WORDS + r")\b", re.I)
QUOTED = re.compile(r'"([^"\n]{1,300})"|“([^”\n]{1,300})”')
URL = re.compile(r"https?://[^\s)\]>\"'`]+")
RECOMMENDS = re.compile(
    r"^\s*consider\b|"
    r"\b(?:recommend\w*|advis\w*|(?:is|are)\s+(?:indicated|warranted)|"
    r"should\s+(?:start|begin|receive|get|switch|continue|stop|undergo|consider|have|add)|"
    r"should\s+be\s+(?:started|given|treated|offered|switched|considered|stopped)|"
    r"(?:consider|suggest)\s+(?:starting|switching|adding|stopping|treatment|therapy)|"
    r"treatment\s+of\s+choice|candidate\s+for|eligible\s+for|"
    r"(?:would|may|could)\s+benefit|options?\s+(?:is|are|include\w*))\b", re.I)
LABELS = re.compile(r"\b(observed|model\s+inference|inference|inferred|hypothes[ie]s)\b", re.I)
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


def statuses_in(text: str) -> list[tuple[str, str, str]]:
    """(name, status, as written) for each name with a status word after it."""
    return [(m.group(1), m.group(2).lower(), m.group(0)) for m in STATUS.finditer(text)
            if named(m.group(1))]


def tokens(text: str) -> set[str]:
    """Every token of ``text``, with the parts after a dot too (p.Y537S also gives Y537S)."""
    out = set()
    for t in TOKEN.findall(text):
        out.add(t)
        out.update(t.split("."))
    return out


def quotes(text: str) -> list[str]:
    return [" ".join((a or b).split()).lower() for a, b in QUOTED.findall(text)]


def links(text: str) -> list[str]:
    return [m.rstrip(".,;:") for m in URL.findall(text)]


def labels(sentence: str) -> set[str]:
    """The evidence labels a sentence gives itself in words ("observed", "a hypothesis")."""
    words = {"observed": OBSERVED, "hypothesis": HYPOTHESIS, "hypotheses": HYPOTHESIS}
    return {words.get(m.lower(), INFERENCE) for m in LABELS.findall(sentence)}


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


def statuses(x) -> set[tuple[str, str]]:
    """(name, status) stated in ``x``: in one string, as a field and its value
    ({"HER2": "negative"}), or as a name and value ({"name": "HER2", "value": "negative"})."""
    out: set = set()
    if isinstance(x, str):
        out |= {(n, s) for n, s, _ in statuses_in(x.translate(HYPHENS))}
    elif isinstance(x, dict):
        fields = [(k, v) for k, v in x.items() if isinstance(k, str)]
        if isinstance(x.get("name"), str):
            fields.append((x["name"], x.get("value")))
        for k, v in fields:
            m = _STATUS_VALUE.match(v) if isinstance(v, str) else None
            if m and named(k):
                out.add((k, m.group(1).lower()))
        for v in x.values():
            out |= statuses(v)
    elif isinstance(x, (list, tuple)):
        for v in x:
            out |= statuses(v)
    return out


def tolerance(decimals: int) -> float:
    """How far a number shown with ``decimals`` decimals may be from the one it rounds."""
    return 0.5 * 10 ** -decimals + 1e-9


def name_found(token: str, known: set[str]) -> bool:
    """A name is found whole, or (hyphenated) each part that is a name is found."""
    if token in known:
        return True
    parts = token.split("-")
    return len(parts) > 1 and all(p in known for p in parts if named(p))


def anchors(text: str) -> dict:
    """What a sentence holds that can be looked up."""
    nums = numbers(text)
    return {"dates": set(DATE.findall(text)), "names": names(text),
            "numbers": [n[:3] for n in nums if n[2] is not None],
            "bare": [n for n in nums if n[2] is None], "quotes": quotes(text),
            "links": [u.lower().rstrip("/") for u in links(text)]}


class Item:
    """One citable item of the results: a dict with a ``ref`` and an evidence label."""

    def __init__(self, tool: str, item: dict):
        texts = strings(item)
        self.tool, self.ref, self.evidence = tool, item["ref"], item["evidence"]
        self.entries = [i for i in item.get("entry_ids", []) if isinstance(i, str)]
        self.dates = {d for s in texts for d in DATE.findall(s)}
        self.tokens = {t for s in texts for t in tokens(s)}
        self.blob = "\n".join(" ".join(s.split()).lower() for s in texts)
        self.pairs = pairs(item)

    def holds(self, value: float, decimals: int, u: str | None) -> bool:
        return any((u is None or u == pu) and abs(abs(value) - pv) <= tolerance(decimals)
                   for pv, pu in self.pairs)

    def score(self, a: dict) -> tuple[int, int]:
        """(anchors held, anchors held other than dates); bare numbers do not count."""
        n = sum(name_found(t, self.tokens) for t in a["names"])
        n += sum(q in self.blob for q in a["quotes"]) + sum(u in self.blob for u in a["links"])
        n += sum(self.holds(v, d, u) for v, d, u in a["numbers"])
        return n + len(a["dates"] & self.dates), n


def items(results) -> list[Item]:
    """Every citable item in the results, once per ref, outermost first."""
    out, seen = [], set()

    def walk(x, tool: str):
        if isinstance(x, dict):
            tool = x["tool"] if isinstance(x.get("tool"), str) else tool
            ref = x.get("ref")
            if isinstance(ref, str) and x.get("evidence") in EVIDENCE and ref not in seen:
                seen.add(ref)
                out.append(Item(tool, x))
            for v in x.values():
                walk(v, tool)
        elif isinstance(x, list):
            for v in x:
                walk(v, tool)

    walk(results, "")
    return out


class Evidence:
    """What the tool results hold, indexed for the checks."""

    def __init__(self, results):
        texts = strings(results)
        self.dates = {d for s in texts for d in DATE.findall(s)}
        self.tokens = {t for s in texts for t in tokens(s)}
        self.blob = "\n".join(" ".join(s.split()).lower() for s in texts)
        self.statuses = statuses(results)
        self.items = items(results)
        by_unit: dict = {}
        for v, u in pairs(results):
            if u is not None:
                by_unit.setdefault(u, []).append(v)
        self.numbers = {u: sorted(vs) for u, vs in by_unit.items()}

    def has_number(self, value: float, decimals: int, u: str) -> bool:
        known = self.numbers.get(u, [])
        tol = tolerance(decimals)
        i = bisect.bisect_left(known, abs(value) - tol)
        return i < len(known) and known[i] <= abs(value) + tol

    def has_bare(self, value: float, decimals: int, a: dict) -> bool:
        """A bare number held by an item that also holds another anchor of the sentence."""
        return any(it.holds(value, decimals, None) and it.score(a)[0] > 0 for it in self.items)


def _missing(sentence: str, ev: Evidence, a: dict) -> list[str]:
    out = [d for d in sorted(a["dates"]) if d not in ev.dates]
    out += [w for v, d, u, w in numbers(sentence) if u is not None and not ev.has_number(v, d, u)]
    out += [w for v, d, _, w in a["bare"] if not ev.has_bare(v, d, a)]
    out += [t for t in a["names"] if not name_found(t, ev.tokens)]
    out += [w for n, s, w in statuses_in(sentence) if (n, s) not in ev.statuses]
    out += [f'"{q}"' for q in a["quotes"] if q not in ev.blob]
    out += [u for u in links(sentence) if u.lower().rstrip("/") not in ev.blob]
    return list(dict.fromkeys(x[:QUOTE] for x in out))


def check(note_text: str, tool_results) -> list[dict]:
    """Per sentence: ``checked`` (it holds something to look up), ``supported``, what the tool
    results do not hold (``missing``) and any recommending language (``recommends``)."""
    ev, memo, out = Evidence(tool_results), {}, []
    for s in sentences(note_text):
        if s not in memo:
            text = s.translate(HYPHENS)
            a = anchors(text)
            missing = _missing(text, ev, a)
            recommends = list(dict.fromkeys(m.group(0).strip()[:QUOTE]
                                            for m in RECOMMENDS.finditer(text)))
            checked = any(a[k] for k in ("dates", "names", "numbers", "bare", "quotes", "links"))
            memo[s] = {"sentence": s, "checked": checked,
                       "supported": not missing and not recommends,
                       "missing": missing, "recommends": recommends}
        out.append(dict(memo[s]))
    return out
