"""Look up every date, number, name, quote and link of a drafted note in what the tools
returned. Deterministic; no model.

A sentence is supported when each of these that it holds is found in the tool results:

* a number with a unit, with that unit (38 U/mL needs a 38 written with U/mL, or a value 38
  with unit U/mL); ``%`` is ``percent``; signs are ignored;
* a bare number, as a number with no unit, in a result item (an entry, a finding, an alert...)
  that also holds another of the sentence's anchors, so "grade 3" does not pass on a 3 somewhere
  else, on 2.6 cm or on a version number;
* a whole number must be the same number (38 and 38.0, 1,200 and 1200); a number written with
  decimals may be rounded, to the precision the note shows (0.04 matches 0.0439);
* an ISO date, exactly;
* a name: a token with letters and digits (ESR1, p.Y537S, pT2, e0025) or in capitals (KRAS, CT);
  a hyphenated token passes when each such part does;
* a name with a status word after it or hyphenated to it (HER2-negative, ER positive, KRAS
  wild-type), or a list of names (ER and HER2 negative, ER/PR positive, positive for ER and PR):
  every name with that word, together in one string of an observed item of the results, or as
  a field and its value ({"HER2": "negative"}). Reference material (a hypothesis) cannot ground
  a status, and neither can a result that negates it ("HER2 is not positive"); a negation after
  the status in a result ("HER2 positive: not confirmed") is not seen. A status inside a quote
  is looked up like any other, and whether it is negated is decided inside the quote: the
  quote's words being in the results does not ground it. Each status word is decided on its
  own: one stated with no recognised name ("margins are positive"), a negated one, and
  "triple-negative" (it names no marker) make the sentence not supported (``unpaired``), even
  when another status in it pairs with a name. So a note states the value, not "high" or
  "positive", for anything that is not a gene or a marker name the record uses;
* a quoted value, word for word (any case), and a link, as the results give them.

What "supported" does not mean: it does not check what a sentence says about these (a rise
written as a fall, a relation between two facts), drug names in lower case, or prose. Only a
status needs an observed item; the rest may be found anywhere in the results, each on its own
(docs/agent.md lists what the check cannot see). A sentence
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
_NAME = r"[A-Za-z0-9][A-Za-z0-9.]{0,40}"
_JOIN = r"(?:,? (?:and|or) |, |/)"
_LIST = _NAME + r"(?:" + _JOIN + _NAME + r"){0,6}"  # bounded: no long backtracking
STATUS_BEFORE = re.compile(r"(?<![\w.])(" + _LIST + r")(?:-| |: | (?:is|are|was|were) )("
                           + _STATUS_WORDS + r")\b", re.I)
STATUS_AFTER = re.compile(r"\b(" + _STATUS_WORDS + r") for (" + _LIST + r")", re.I)
STATED = re.compile(r"\btriple[- ]negative\b|\b(?:" + _STATUS_WORDS + r")\b", re.I)
_JOINER = re.compile(_JOIN)
NOT_FACTS = ("version", "consequence", "n", "day")  # bookkeeping, not facts about the patient
# "non" counts only right before the name: "non-small cell ... EGFR positive" is no negation
NEGATION = re.compile(r"\b(?:not|no|never|without|neither|nor)\b|\bnon[- ]?$", re.I)
CLAUSE = re.compile(r"[;.!?\n]")
_STATUS_VALUE = re.compile(r"\s*(" + _STATUS_WORDS + r")\b", re.I)
QUOTED = re.compile(r'"([^"\n]{1,300})"|“([^”\n]{1,300})”')
URL = re.compile(r"https?://[^\s)\]>\"'`]+")
RECOMMENDS = re.compile(
    r"^\s*consider\b|"
    r"\b(?:recommend\w*|advis\w*|(?:is|are)\s+(?:indicated|warranted)|"
    r"should\s+(?:start|begin|receive|get|switch|continue|stop|undergo|consider|have|add)|"
    r"should\s+be\s+(?:started|given|treated|offered|switched|considered|stopped)|"
    r"(?:should|could|may|might|can)\s+be\s+(?:considered|started|given|offered|tried)|"
    r"(?:consider|suggest)\s+(?:starting|switching|adding|stopping|treatment|therapy)|"
    r"treatment\s+of\s+choice|candidate\s+for|eligible\s+for|"
    r"(?:would|may|could|might)\s+benefit|options?\s+(?:is|are|include\w*))\b", re.I)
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


def _negated(text: str, start: int) -> bool:
    """A negation (not, no, never, without, neither, nor, non-) earlier in the clause that ends
    at ``start``."""
    clause = CLAUSE.split(text[:start])[-1]
    return bool(NEGATION.search(clause))


def statuses_in(text: str) -> list[tuple[list[tuple[str, str]], str, tuple[int, int]]]:
    """([(name, status)], as written, the status word's span) for each status stated of a name
    or a list of names, in ``text`` with its whitespace made single. Names that are not names
    (``named``) are left out, and so is a status negated in its clause ("not HER2 positive",
    "non-HER2-positive"): it is not a clean statement either way."""
    text = " ".join(text.split())
    found = [(m.group(1), m.group(2), m.group(0), m.span(2), m.start())
             for m in STATUS_BEFORE.finditer(text)]
    found += [(m.group(2), m.group(1), m.group(0), m.span(1), m.start())
              for m in STATUS_AFTER.finditer(text)]
    out = []
    for names_, status, written, span, start in found:
        listed = (n.rstrip(".") for n in _JOINER.split(names_))  # "PR." ends a sentence
        got = [(n, status.lower()) for n in listed if named(n)]
        if got and not _negated(text, start):
            out.append((got, written, span))
    return out


def unpaired(text: str) -> list[str]:
    """Each status word in ``text`` (quotes left out) that no recognised name was stated with:
    "margins are positive", a negated status, and always "triple-negative", which names no
    marker."""
    text = " ".join(QUOTED.sub(" ", text).split())
    spans = [span for _, _, span in statuses_in(text)]
    out = [m.group(0) for m in STATED.finditer(text)
           if m.group(0).lower().startswith("triple")
           or not any(a <= m.start() and m.end() <= b for a, b in spans)]
    return list(dict.fromkeys(w[:QUOTE] for w in out))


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
        paired = isinstance(v, (int, float)) and not isinstance(v, bool) and isinstance(u, str)
        if paired:
            out.append((abs(float(v)), unit(u.strip()) or None))
        for k, val in x.items():
            if k not in NOT_FACTS and not (paired and k == "value"):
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
        out |= {p for got, _, _ in statuses_in(x.translate(HYPHENS)) for p in got}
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
    """How far a stored number may be from one the note shows with ``decimals`` decimals: a
    whole number must be the same number; one with decimals may be rounded to them."""
    return 0.5 * 10 ** -decimals + 1e-9 if decimals else 1e-9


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
        self.item, self.tool, self.ref, self.evidence = item, tool, item["ref"], item["evidence"]
        self.entries = [i for i in item.get("entry_ids", []) if isinstance(i, str)]
        self.dates = {d for s in texts for d in DATE.findall(s)}
        self.tokens = {t for s in texts for t in tokens(s)}
        self.blob = "\n".join(" ".join(s.split()).lower() for s in texts)
        self.pairs = pairs(item)

    def holds(self, value: float, decimals: int, u: str | None) -> bool:
        """The number with the same unit; a bare number only as a number with no unit."""
        return any(u == pu and abs(abs(value) - pv) <= tolerance(decimals)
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
        self.items = items(results)
        self.statuses = {p for it in self.items if it.evidence == OBSERVED
                         for p in statuses(it.item)}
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
    out += [w for got, w, _ in statuses_in(sentence)  # quoted or not: a quote grounds no status
            if not all(p in ev.statuses for p in got)]
    # again per quote: a negation outside the quote ("not the model, states ...") excuses nothing
    out += [w for x, y in QUOTED.findall(sentence) for got, w, _ in statuses_in(x or y)
            if not all(p in ev.statuses for p in got)]
    out += [f'"{q}"' for q in a["quotes"] if q not in ev.blob]
    out += [u for u in links(sentence) if u.lower().rstrip("/") not in ev.blob]
    return list(dict.fromkeys(x[:QUOTE] for x in out))


def check(note_text: str, tool_results) -> list[dict]:
    """Per sentence: ``checked`` (it holds something to look up), ``supported``, what the tool
    results do not hold (``missing``), any recommending language (``recommends``) and any
    status stated with no name to look it up by (``unpaired``)."""
    ev, memo, out = Evidence(tool_results), {}, []
    for s in sentences(note_text):
        if s not in memo:
            text = s.translate(HYPHENS)
            a = anchors(text)
            missing = _missing(text, ev, a)
            loose = unpaired(text)  # leaves quotes out; _missing looks a quoted status up
            recommends = list(dict.fromkeys(m.group(0).strip()[:QUOTE]
                                            for m in RECOMMENDS.finditer(text)))
            checked = any(a[k] for k in ("dates", "names", "numbers", "bare", "quotes", "links"))
            memo[s] = {"sentence": s, "checked": checked,
                       "supported": not missing and not recommends and not loose,
                       "missing": missing, "recommends": recommends, "unpaired": loose}
        out.append(dict(memo[s]))
    return out
