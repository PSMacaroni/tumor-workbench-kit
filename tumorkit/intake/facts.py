"""Facts a report states, found by named patterns: a general set (tumor size, grade, stage, pT,
pN, margins and the closest margin, lymph nodes, lymphovascular invasion, laterality, ECOG) and
one set per cancer, keyed by its name in lower case. Each fact keeps the words it came from: its
``sentence`` and the character offsets ``start`` and ``end`` of that sentence in the text, so
``" ".join(text[start:end].split()) == sentence``. A match with a negation or a hedge near it
(never past the next fact), or in a clause said of another time or person, a plan, a
differential or a condition, is not a fact; ``set_aside`` lists it with the reason. A rule
match is not a pathologist's read.

The rules are adapted from MuFFLe++ ``workbench/documents.py`` (``extract``, ``_receptors``,
``_two_answers``, ``_LEGEND``) and ``imports.stated``. The precision MuFFLe++ measured on TCGA
reports was measured on its rules, not these, and is not claimed here. No staging table is used:
a stage is read only as the report writes it.

The rules run on clauses whose whitespace is collapsed to single spaces, so a pattern's spaces
are single and no run of optional whitespace can make a pattern slow.
"""

from __future__ import annotations

import re
from bisect import bisect_left, bisect_right
from functools import lru_cache

RULES_VERSION = "kit report rules 2 (2026-11-16)"
MAX_CLAUSE = 500  # characters the rules look at at once: a longer clause is cut into pieces
WINDOW = 80       # characters before and after a match searched for a negation
NEGATION = re.compile(r"\b(?:no|not|without|negative for|free of|absence of|resolved|"
                      r"rule[ds]? out)\b", re.I)
NEGATED_AFTER = re.compile(r"\b(?:not (?:seen|identified|present|demonstrated|evident)|absent|"
                           r"ruled out|excluded)\b", re.I)
HEDGE = re.compile(r"\b(?:possible|possibly|probable|probably|may(?!\s*\d)|might|could|"
                   r"cannot be excluded|cannot exclude|suspicious|suspected|concerning for|"
                   r"equivocal|indeterminate|questionable|likely|suggest\w*|versus|vs)\b|\?", re.I)
# a line that ends in a dash runs on into the next only when the next starts with a status word
# in lower case ("ER-\npositive and PR-\nnegative"); "ER-\nPositive lymph nodes: 2/10" ends there
CLAUSE = re.compile(r"(?<=[.!;])\s+|(?:(?<![-–])|(?!\n+(?-i:(?:positive|negative|pos|neg)\b)))"
                    r"\n+|\bbut\b|\bhowever\b|\balthough\b|\bexcept\b", re.I)
_WORD = re.compile(r"\S+")


def stated(clause: str, m: re.Match, hedged: bool | None = None) -> str | None:
    """Why a match in a clause does not count (negated or hedged), or None when it is stated.
    ``hedged``: whether the clause is hedged, when the caller has looked once already."""
    lo, hi = max(0, m.start() - WINDOW), min(len(clause), m.end() + WINDOW)
    # never start or end the window inside a word; the edge moves to the word's end (or start),
    # so a negation joined to it by punctuation ("x(no residual") stays inside
    while 0 < lo < m.start() and clause[lo - 1].isalnum() and clause[lo].isalnum():
        lo += 1
    while m.end() < hi < len(clause) and clause[hi - 1].isalnum() and clause[hi].isalnum():
        hi -= 1
    if NEGATION.search(clause[lo: m.start()]) or NEGATED_AFTER.search(clause[m.end(): hi]):
        return "negated"
    if hedged is None:
        hedged = HEDGE.search(clause) is not None
    return "hedged" if hedged else None


def spans(text: str) -> list[tuple[int, int]]:
    """(start, end) in ``text`` of each clause the rules read, ``end`` exclusive. A clause
    longer than ``MAX_CLAUSE`` (counting single spaces) is cut at spaces into pieces, never at a
    hyphen, so "lympho-vascular" or "Ki-67" stays whole; a word longer than that is cut."""
    out: list[tuple[int, int]] = []
    pos = 0
    for m in CLAUSE.finditer(text):
        _cut(text, pos, m.start(), out)
        pos = m.end()
    _cut(text, pos, len(text), out)
    return out


def _cut(text: str, a: int, b: int, out: list) -> None:
    start = end = None
    length = 0
    for w in _WORD.finditer(text, a, b):
        ws, we = w.span()
        n = we - ws
        if start is not None and length + 1 + n <= MAX_CLAUSE:
            end, length = we, length + 1 + n
            continue
        if start is not None:
            out.append((start, end))
        while n > MAX_CLAUSE:
            out.append((ws, ws + MAX_CLAUSE))
            ws, n = ws + MAX_CLAUSE, n - MAX_CLAUSE
        start, end, length = ws, we, n
    if start is not None:
        out.append((start, end))


def clauses(text: str) -> list[str]:
    """The clauses the rules read (``spans``), whitespace runs collapsed to one space."""
    return [" ".join(text[s:e].split()) for s, e in spans(text)]


def _rx(pattern: str) -> re.Pattern:
    return re.compile(pattern, re.I)


# a number that is one end of a range ("10 - 20%", "1 to 10%", "2-3 mm", "1/2") gives no fact
_NOT_RANGE_END = (r"(?<!\d-)(?<!\d–)(?<!\d -)(?<!\d –)(?<!\d - )(?<!\d – )(?<!\d to )"
                  r"(?<!\d or )(?<!\d/)(?<!\d /)")
_NOT_RANGE_START = r"(?! ?(?:-|–|/|to|or) ?\d)"
# a bound is not a value: "less than 1%", "greater than 10%", "at least 2 mm"
_NOT_BOUND = (r"(?<!less than )(?<!greater than )(?<!more than )(?<!fewer than )"
              r"(?<!at least )(?<!at most )(?<!up to )(?<!over )(?<!under )(?<!below )"
              r"(?<!above )(?<![<>≤≥] )(?<![<>≤≥]= )(?<!or equal to )(?<!than about )"
              r"(?<!than approximately )(?<!to about )(?<!to approximately )")
# a number not read two ways: "6,500" and "2.3.4" are refused, never read as 6 or 500
_N = (rf"(?<![\d.,]){_NOT_RANGE_END}{_NOT_BOUND}(\d+(?:\.\d+)?)(?![\d,.]?\d)"
      rf"{_NOT_RANGE_START}")
# not "<1%" (a cutoff) nor either end of a range
_PCT = rf"(?<![<>≤≥\d.,\-–]){_NOT_RANGE_END}{_NOT_BOUND}(\d{{1,3}}(?:\.\d+)?) ?%"
_COUNT = rf"(\d{{1,3}})\b(?![,.]\d)(?! ?/){_NOT_RANGE_START}"  # a count, not "1,2" or "1-2"
_ROMAN = {"I": "1", "II": "2", "III": "3", "IV": "4"}
_DIFF = {"well": "1", "moderately": "2", "poorly": "3"}
_LVI = {"present": "present", "identified": "present", "seen": "present", "positive": "present",
        "noted": "present", "absent": "absent", "not identified": "absent", "not seen": "absent",
        "negative": "absent", "indeterminate": "indeterminate"}
_KN = _rx(r"\b(\d{1,3}) ?(?:/|of) ?(\d{1,3}) (?:\w+ )?(?:lymph )?nodes?\b|"
          r"\blymph nodes?[^.()]{0,60}?\((\d{1,3}) ?/ ?(\d{1,3})\)|"
          r"\blymph nodes? ?: ?(\d{1,3}) ?(?:/|of) ?(\d{1,3}) (?:positive|involved)\b|"
          r"\blymph node status ?: ?(?:positive|negative) ?(\d{1,3}) ?/ ?(\d{1,3})|"
          r"\blymph nodes? ?: ?(\d{1,3}) ?/ ?(\d{1,3})\b")
# words after a grade that make it an adverse event's grade, not the tumour's
_ADVERSE = _rx(r"\b(?:adverse|toxicit(?:y|ies)|neutropenia|an(?:a)?emia|thrombocytopenia|nausea|"
               r"vomiting|diarrh(?:o)?ea|fatigue|neuropathy|rash|mucositis|ctcae|febrile)\b")


def _grade(m):
    if _ADVERSE.search(m.string, m.end(), m.endpos):
        return None
    word = (m.group(1) or m.group(3) or "").lower()
    n = m.group(2) or m.group(4)
    return _DIFF.get(word) or _ROMAN.get((n or "").upper(), n)


def _margins(m):
    v = " ".join(m.group(1).lower().split())
    return ("negative" if v in ("free", "clear", "uninvolved", "not involved")
            else "positive" if v == "involved" else v)


def _lvi(m):
    return "absent" if m.group(1) else _LVI.get(" ".join((m.group(2) or "").lower().split()))


def _kn(i):
    """The positive (i=0) or examined (i=1) count of a "k of n" match, when k is not above n."""
    def value(m):
        k, n = next((m.group(j), m.group(j + 1)) for j in (1, 3, 5, 7, 9) if m.group(j))
        return (k, n)[i] if int(k) <= int(n) else None
    return value


def _group(m):
    return m.group(1).lower()


def _first(m):
    return next(g for g in m.groups() if g).lower()


def _measure(m):
    n, unit = next((m.group(i), m.group(i + 1)) for i in range(1, m.re.groups, 2) if m.group(i))
    return f"{float(n):g} {unit.lower()}"


def _pct(m):
    return f"{float(m.group(1)):g}%"


def _pn(m):
    """"pN1a", "pN0(i+)": the suffix kept as written, spaces dropped, OCR's O read as 0."""
    suffix = (m.group(3) or "") + (m.group(4) or "").replace(" ", "")
    return f"{m.group(1)}N{m.group(2).upper().replace('O', '0')}{suffix}"


GENERAL = [  # (field, name, pattern, value)
    ("size", "Tumor size", _rx(
        r"\b(?:tumou?r size|size of (?:the )?(?:invasive )?(?:tumou?r|carcinoma)|"
        r"(?:greatest|maximum|largest) dimension(?: (?:of )?invasive component)?|"
        r"(?:largest )?(?:invasive )?tumou?r measures)[^0-9.]{0,40}?" + _N +
        r" ?(?:x ?\d+(?:\.\d+)? ?){0,2}(cm|mm)\b"), _measure),
    # a grade names its system (MuFFLe++ _GRADE), so "grade 3 neutropenia" is not one; "overall"
    # and "combined" count only before "histologic" or "Nottingham" or after a "Grade:" label;
    # an adverse-event word after it refuses it; or a differentiation phrase on its own
    ("grade", "Grade", _rx(
        r"\b(?:(?:overall|combined) (?:histologic(?:al)?|nottingham)|nottingham|histologic(?:al)?|"
        r"elston|bloom[- ]?richardson|sbr|scarff)(?: (?:combined|histologic(?:al)?|modified))* "
        r"grade ?(?:\( ?1 ?, ?2 ?,? ?:? ?3 ?\))?(?: ?\((?:nottingham|elston|sbr|modified "
        r"[a-z -]{0,30})\))? ?[:=]? ?(?:grade ?)?(?:(well|moderately|poorly)[ -]"
        r"differentiated ?)?\(? ?(?:G ?)?(III|II|I|[1-3])?\b(?: ?(?:/|of) ?(?:III|3))?"
        + _NOT_RANGE_START + r"|\b(well|moderately|poorly)[ -]differentiated\b|"
        r"\bgrade ?: ?(?:overall|combined) (?:grade ?)?:? ?(III|II|I|[1-3])\b" + _NOT_RANGE_START),
     _grade),
    ("pT", "pT", re.compile(r"(?<![A-Za-z])(y?p)T ?(is|[0-4xX])(mi|[a-d])?(?:\b|(?=N))"),  # case
     lambda m: f"{m.group(1)}T{m.group(2).replace('x', 'X')}{m.group(3) or ''}"),
    # pN alone with its suffix ("pN0(i+)", "pN1(sn)"), or the N that follows a pT ("pT2N1a",
    # "pT2 N1 M0", "pT1c(m)NOMX"); OCR's letter O read as 0 ("pNO")
    ("pN", "pN", re.compile(r"(?<![A-Za-z])(y?p)N ?([0-3oOxX])(mi|[a-c])?"
                            r"(?:( ?\((?:i|mol|sn) ?[+-]?\))|\b)"), _pn),
    ("pN", "pN", re.compile(r"(?<![A-Za-z])(y?p)T ?(?:is|[0-4xX]) ?(?:mi|[a-d])?"
                            r"(?: ?\((?:m|\d+)\))?[ ,]{0,2}(?:\(sn\) ?)?N ?([0-3oOxX])(mi|[a-c])?"
                            r"(?:( ?\((?:i|mol|sn) ?[+-]?\))|(?![a-z0-9]|S\b))"), _pn),
    # not "T Stage: 2" (a TNM form field) nor an assay's boilerplate (MuFFLe++ _STAGE); the
    # T/N/M look-behind is case-sensitive, so "at stage II" still reads, and "TNM stage" reads
    ("stage", "Stage", _rx(
        r"(?-i:(?:(?<=TNM )|(?<![TNM] )(?<![TNM])))\b(?:ajcc )?(?:pathologic(?:al)? |summary |"
        r"clinical |prognostic )?stage(?: group(?:ing)?)? ?[:=]? ?(0|IV|I{1,3}|[1-4])([ABC])?\b"
        r"(?![/\d])(?!,? node-(?:positive|negative) breast cancer patients)"),
     lambda m: "Stage " + {"1": "I", "2": "II", "3": "III", "4": "IV"}.get(
         m.group(1).upper(), m.group(1).upper()) + (m.group(2) or "").upper()),
    ("margins", "Margins", _rx(
        r"\bmargins?(?: status)?(?: are| is)? ?[:\-]? ?(?:all )?(negative|positive|close|free|"
        r"clear|uninvolved|involved|not involved)\b(?! by [a-z ]+:)"),  # not a form label
     _margins),
    ("margin_distance", "Closest margin", _rx(
        r"\b(?:closest|nearest) (?:surgical )?margin[^0-9]{0,40}?" + _N + r" ?(cm|mm)\b|"
        + _N + r" ?(cm|mm) from the (?:closest|nearest) (?:\w+ )?margin"),
     _measure),
    ("nodes_positive", "Lymph nodes positive", _rx(
        r"\b(?:lymph nodes? positive|positive lymph nodes?|(?:number of )?(?:lymph )?nodes "
        r"(?:positive|involved)|number of (?:positive|involved) (?:lymph )?nodes?)"
        r"(?: \(\w+\))? ?[:=]? ?" + _COUNT), lambda m: m.group(1)),
    ("nodes_examined", "Lymph nodes examined", _rx(
        r"\b(?:lymph nodes? (?:examined|removed|identified|retrieved)|(?:number of )?"
        r"(?:lymph )?nodes examined|total (?:number of )?(?:lymph )?nodes)(?: \(\w+\))? ?[:=]? ?"
        + _COUNT), lambda m: m.group(1)),
    ("nodes_positive", "Lymph nodes positive", _KN, _kn(0)),
    ("nodes_examined", "Lymph nodes examined", _KN, _kn(1)),
    ("lvi", "Lymphovascular invasion", _rx(
        r"\b(no (?:evidence of )?)?(?:(?:lympho-?vascular|lymph-?vascular|angiolymphatic|"
        r"vascular ?/ ?lymphatic|venous ?/ ?lymphatic)(?: space)? invasion|LVI\b) ?(?:is )?[:\-]? ?"
        r"(present|absent|not identified|identified|not seen|seen|negative|positive|"
        r"indeterminate|noted)?"), _lvi),
    ("laterality", "Laterality", _rx(r"\blaterality ?[:=]? ?(left|right|bilateral)\b"), _group),
    ("ecog", "ECOG performance status", _rx(
        r"\bECOG(?: (?:PS|performance status))? ?[:=]? ?([0-4])\b" + _NOT_RANGE_START), _group),
]

# ------------------------------------------------------------------------------- breast
# the receptor rules of MuFFLe++ ``_receptors``: a receptor's name, then its status; a status
# word is never derived from a percentage or a score
_ER = r"\b(?:ER|o?estrogen(?: receptors?)?)\b"
_PR = r"\b(?:PR|PgR|progesterone(?: receptors?)?)\b"
_HER2 = r"\b(?:HER[- ]?2(?: ?/? ?-? ?neu)?|HER[- ]?2neu|ERBB2|c-?erbB-?2|herceptest)\b"
_KI67 = r"\b(?:Ki-?67|MIB-?1)\b"
_HR = r"\bhormone[- ]receptors?\b"
_ANY = f"(?:{_ER}|{_PR}|{_HER2}|{_KI67}|{_HR})"
_NOT_NEXT = rf"(?:(?!{_ANY})[^.;%])"   # what follows a name, up to the next receptor named
_NOT_NEXT_PCT = rf"(?:(?!{_ANY})[^.;])"  # the same, across a % ("(95%, Allred 8)")
# a status word after the name (a clone or an intensity between them: "Estrogen receptor (clone
# SP1): positive", "ER: strongly positive"), not a definition ("positive is defined as",
# "negative < 6.5", "positive for ER": the list form) nor a label ("NEG-HER2")
_INTENSITY = r"(?:(?:strongly|weakly|moderately|focally|diffusely|patchy) )?"
_WORDS = "positive|negative|pos|neg{e}"  # {e}: "|equivocal" for HER2
# "(" before the word only when ")" or ", n%" follows it ("ER (positive, 90%)"), never a
# control ("ER (positive control stained appropriately): negative" is ER negative)
_STATUS = (r"(?: \([^()]{{0,60}}\))?(?: by (?:immunohistochemistry|IHC|FISH|CISH|SISH|ISH))?"
           r"(?: status)?(?: is| are)? ?[:\-]? ?"
           rf"(?:\( ?(?={_INTENSITY}(?:{_WORDS})\b ?(?:\)|, ?\d)))?{_INTENSITY}"
           rf"(?P<v>{_WORDS})\b(?! ?controls?\b)"
           r"(?! ?(?:[<>=≤≥]|is defined|for\b))(?!-[A-Za-z])")
_NEXT_NAME = rf"(?: (?:{_ER}|{_PR}|{_HER2}))"
# a sign right after the name ("ER+", "PR: +", "ER+/PR+"); a dash counts as negative only when
# attached to the name with nothing after it but a separator ("ER-.", "ER-/PR+", "ER- PR+"),
# never a dash used as a separator ("Estrogen receptor - positive", "HER2 - (see addendum)",
# "ER -" at a line's end followed by "positive"): MuFFLe++ _POL, made stricter
# The ruling in full: "+" attached to the name is a sign whatever follows; a dash attached
# ("ER-") is a sign before a separator, the end, a bracket or the next name; a sign standing
# apart ("ER -", "PR: -", "ER +") only before a separator, the end, the next name (a "+" only)
# or a bracket that holds a percent or a score. "+/-" is neither ("ER +/- (weak)").
_SEP_AFTER = r"(?= ?(?:[/,;.)]|$))"
_SCORE_BRACKET = r"(?= ?\( ?(?:\d|score|allred))"
_SIGN = (rf"(?:(?P<v>\+)(?! ?/ ?-)"
         rf"|(?P<m>-)(?:{_SEP_AFTER}|(?= ?\()|(?={_NEXT_NAME}))"
         rf"| ?:? ?(?P<p>\+)(?! ?/ ?-)(?:{_SEP_AFTER}|{_SCORE_BRACKET}|(?={_NEXT_NAME}))"
         rf"| ?:? ?(?P<n>-)(?:{_SEP_AFTER}|{_SCORE_BRACKET}))")
# a sign in a list of signs ("+/+/-")
_SIGN_ONLY = r"[+-](?= ?(?:[^ A-Za-z0-9(]|$))"
_POLARITY = {"pos": "positive", "neg": "negative", "+": "positive", "-": "negative"}
_NAMES = (("er", "ER", _ER), ("pr", "PR", _PR), ("her2", "HER2", _HER2))
_NAME = "|".join(rx for _, _, rx in _NAMES)
_TERM = _rx("|".join(f"(?P<{f}>{rx})" for f, _, rx in _NAMES))
_VAL = rf"(?:{_INTENSITY}(?:positive|negative|pos|neg|equivocal)\b|{_SIGN_ONLY})"
_VAL_RX = _rx(_VAL)
_STATUS_WORD = _rx(r"\b(?:positive|negative|pos|neg)\b")
_PAREN = re.compile(r"\([^()]*\)")
# what a status word or sign right after a name looks like: the end of a list of names
_OWN_STATUS = rf"(?! ?[:\-]? ?(?:{_VAL}))"
# names joined, then their values, a percent or a score in brackets after each:
# "ER/PR positive", "ER and PR are negative", "ER/PR/HER2: +/+/-", "ER, PR, HER2: positive,
# positive, negative", "ER/PR: positive (95%)/negative (0%)". A match never starts right after
# a joiner, so a long run of names is not tried again from each of its names (speed)
_VAL_NOTE = r"(?: ?\([^()]{0,20}\))?"
_JOINED = _rx(rf"(?<![/,&] )(?<![/,&])(?<!\band )(?P<names>(?:{_NAME})(?: ?(?:/|,|and|&) ?"
              rf"(?:{_NAME}))+)(?: receptors?)?(?: status)?(?: are| is)? ?:? ?"
              rf"(?P<vals>{_VAL}{_VAL_NOTE}(?: ?(?:/|,|and|&) ?{_VAL}{_VAL_NOTE})*)")
# "positive for ER and PR": the list stops at a name followed by its own status
# ("negative for HER2, ER positive" is HER2 negative only)
_FOR = _rx(rf"\b(?P<v>positive|negative) (?:for|of) (?P<names>(?:{_NAME})(?: receptors?)?"
           rf"(?: ?(?:,|and|&|/|or) ?(?:{_NAME})(?: receptors?)?)*){_OWN_STATUS}")
# rule fields whose match claims its span from single statements of these fields
# (a percent or an Allred score in a joined list is claimed too: which name it belongs to is
# not read; an IHC score is HER2's alone and stays)
CLAIMS = {"receptors_joined": ("er", "pr", "her2", "er_percent", "pr_percent", "er_allred",
                               "pr_allred"),
          "receptors_for": ("er", "pr", "her2")}
CHECK_AFTER = ("receptors_joined",)  # lists refused when a stray status word follows them

# a HER2 scoring legend is not a result (MuFFLe++ _LEGEND): "Negative 0-1+, Equivocal 2+",
# "2=INDETERMINATE", "score of 2 are considered borderline", "... that is interpreted as"
_CAT = r"(?:negative|positive|equivocal|borderline|indeterminate)"
_BAND = (r"(?:score(?: ?[:=])? ?)?(?:[<>≤≥]=? ?)?\d+(?:\.\d+)?(?: ?[%+])?"
         r"(?: ?(?:-|–|/|,|or|to) ?\d+(?:\.\d+)?(?: ?[%+])?)?")
_LEGEND = _rx(rf"(?P<list>(?:\b{_CAT}\W{{0,4}}{_BAND}[ .,;:)\]]*(?:and )?){{2,}})|"
              rf"\b[0-3] ?\+? ?(?:=|(?:is|are) considered) ?{_CAT}\b|"
              rf"\bthat (?:is|are) interpreted as {_CAT}\b")
_ZERO_OR_1 = r" ?(?:or|/|-|–|to) ?1 ?\+"  # "zero or 1+", "0/1+": a band, not 1+
_IHC = (rf"(?:\b(?P<band>0|zero){_ZERO_OR_1}|(?<![\d.\-–])(?P<s>[0-3]) ?\+|"
        rf"\b(?:score|ihc) ?(?:of ?)?[:=]? ?(?P<z>0)\b(?!\.?\d|{_ZERO_OR_1}))")
_IHC_RX = _rx(_IHC)
_ISH = (r"\b(?:(?P<a>not amplified|non-?amplified|no\.? amplification|amplified)\b|"
        r"(?P<b>positive|negative) by (?:FISH|CISH|SISH|ISH)\b)")
_ISH_RX = _rx(_ISH)
_HER2_RX, _ANY_RX = _rx(_HER2), _rx(_ANY)


@lru_cache(maxsize=16)
def _legends(clause: str) -> tuple:
    """Where a clause holds a HER2 scoring legend (a list names two categories or more); found
    once per clause, however many matches ask."""
    return tuple(m.span() for m in _LEGEND.finditer(clause)
                 if not m["list"]
                 or len({c.lower() for c in re.findall(_CAT, m["list"], re.I)}) > 1)


@lru_cache(maxsize=16)
def _names_at(clause: str) -> tuple:
    """Where each receptor's name starts in a clause, in order."""
    return tuple(m.start() for m in _ANY_RX.finditer(clause))


def _in_legend(clause: str, at: int) -> bool:
    return any(a <= at < b for a, b in _legends(clause))


def _ihc_value(m) -> str:
    if m["band"]:
        return "0 or 1+"
    return "0" if m["z"] or m["s"] == "0" else f"{m['s']}+"


def _sign_at(m) -> int:
    """Where the status word or sign of ``m`` starts."""
    g = next(k for k in ("v", "m", "p", "n") if m.groupdict().get(k))
    return m.start(g)


def _status(m):
    g = m.groupdict()
    v = (g.get("v") or g.get("m") or g.get("p") or g.get("n") or "").lower()
    return _POLARITY.get(v, v) or None


def _two_answers(value: str, s: str, b: int, after: int | None = None,
                 stop: int | None = None) -> bool:
    """A HER2 status word its own IHC score argues against (MuFFLe++ ``_two_answers``):
    positive with 0 or 1+ (or 2+ unless the stretch says amplified), negative with 3+: an OCR'd
    form whose answers slid a row, a comment that runs on, "weakly positive (2+)". The stretch
    starts after HER2's name at ``b`` and ends at the next receptor named after the status word
    (at ``after``), at most 120 characters on; it runs into the next clause ("HER2/NEU:
    positive. zero or 1+"), and an alias in brackets ("HER2 (ERBB2)") does not end it."""
    after = b if after is None else after
    stop = min(next((a for a in _names_at(s) if a >= after), len(s)), max(b, after) + 120,
               len(s) if stop is None else stop)
    legends = _legends(s)
    ihc = next((x for x in _IHC_RX.finditer(s, b, stop)
                if not any(a <= x.start() < e for a, e in legends)), None)
    ish = _ISH_RX.search(s, b, stop)
    score = ihc and _ihc_value(ihc)
    amplified = ish is not None and (ish["a"] or ish["b"]).lower() in ("amplified", "positive")
    return bool(value == "positive" and (score in ("0", "1+", "0 or 1+") or score == "2+"
                                         and not amplified)
                or value == "negative" and score == "3+")


_SCORE_NEXT = _rx(r" ?\( ?(?:IHC ?|score ?)?[0-3] ?\+")


def _her2_status(m):
    at = _sign_at(m)
    if _in_legend(m.string, at):
        return None
    v = _status(m)
    if v == "equivocal" and _SCORE_NEXT.match(m.string, m.end()):
        return None  # "Equivocal (Score 2+)": the score is read, the status left unread
    return None if _two_answers(v, m.string, _HER2_RX.match(m.string, m.start()).end(),
                                m.end()) else v


def _values(s: str, a: int, b: int) -> list[tuple[int, str]]:
    """(position, value) of each status word or sign in ``s[a:b]``, not inside brackets."""
    notes = [p.span() for p in _PAREN.finditer(s, a, b)]
    out = []
    for v in _VAL_RX.finditer(s, a, b):
        if not any(x <= v.start() < y for x, y in notes):
            word = v.group().split()[-1].lower()
            out.append((v.start(), _POLARITY.get(word, word)))
    return out


def _pairs(names: str, values: list, s: str, end: int, own: bool):
    """(field, name, value) for each receptor named, paired in order with its value; one value
    for every name when only one is written; ``[]`` (nothing read, the text still claimed) when
    the counts differ, a value cannot be the receptor's (equivocal is HER2's only), HER2's value
    sits in a scoring legend, or its own IHC score argues against it: looked for from HER2's
    own value, its bracketed note included, when the values follow the names (``own``), else
    after the match. HER2 "equivocal" is left unread (its IHC score is its own fact)."""
    keys = [next(k for k, v in t.groupdict().items() if v) for t in _TERM.finditer(names)]
    if len(values) == 1:
        values = values * len(keys)
    if len(values) != len(keys):
        return []
    label = {f: n for f, n, _ in _NAMES}
    for i, (k, (at, w)) in enumerate(zip(keys, values, strict=True)):
        if w == "equivocal" and k != "her2":
            return []
        if k == "her2":
            b = at if own else end
            stop = next((p for p, _ in values[i + 1:] if p > at), None) if own else None
            if _in_legend(s, at) or _two_answers(w, s, b, b, stop):
                return []
    return [(k, label[k], w) for k, (_, w) in zip(keys, values, strict=True)
            if not (k == "her2" and w == "equivocal")]


def _joined(m):
    s = m.string
    return _pairs(m["names"], _values(s, m.start("vals"), m.end("vals")), s, m.end(), True)


def _status_follows(ext: str, n: int, c: tuple, cands: list) -> bool:
    """Whether a status word follows list ``c`` before the next receptor named or the clause's
    end, outside every other rule's match ("ER and PR positive, margins negative" is fine)."""
    stop = min(next((a for a in _names_at(ext) if a >= c[1]), n), n)
    return any(not any(o is not c and o[0] <= w.start() < o[1] for o in cands)
               for w in _STATUS_WORD.finditer(ext, c[1], stop))


def _for(m):
    return _pairs(m["names"], [(m.start("v"), m["v"].lower())], m.string, m.end(), False)


def _her2_ihc(m):
    return None if _in_legend(m.string, m.start("ihc")) else _ihc_value(m)


def _her2_ish(m):
    v = (m["a"] or m["b"]).lower()
    return "amplified" if v in ("amplified", "positive") else "not amplified"


def _receptor(field: str, name: str, rx: str) -> list:
    """A receptor's status rules: the word after its name, and a sign."""
    return [(field, name, _rx(rx + _STATUS.format(e="")), _status),
            (field, name, _rx(rx + _SIGN), _status)]


_TYPES = {"duct": "invasive ductal carcinoma", "ductal": "invasive ductal carcinoma",
          "lobular": "invasive lobular carcinoma",
          "ductal and lobular": "mixed ductal and lobular carcinoma",
          "lobular and ductal": "mixed ductal and lobular carcinoma",
          "colloid": "mucinous carcinoma"}


def _histologic_type(m):
    word = (m.group(2) or m.group(3) or m.group(4) or "").lower()
    return _TYPES.get(word, f"{word} carcinoma")


_HER2_STATUS = _STATUS.format(e="|equivocal")
BREAST = [
    ("histologic_type", "Histologic type", _rx(
        r"\b(?:(invasive|infiltrating) (?:mammary )?(ductal and lobular|lobular and ductal|ductal|"
        r"duct|lobular|mucinous|tubular|medullary|metaplastic|micropapillary|papillary|cribriform|"
        r"apocrine)\b(?: (?:mammary )?carcinoma| adenocarcinoma)?|"
        r"(mucinous|tubular|medullary|metaplastic|colloid) carcinoma|(ductal) adenocarcinoma)"),
     _histologic_type),
    ("nottingham_score", "Nottingham score", _rx(
        r"\b(?:total )?nottingham score ?[:=]? ?([3-9])\b(?: ?/ ?9)?|"
        r"\btotal score ?[:=]? ?([3-9]) ?/ ?9|"
        r"\bgrade:? [1-3] \(score ([3-9])(?: ?/ ?9)?\)"), _first),
    *[(field, name, _rx(rf"\b(?:{words})(?: score)? ?[:=]? ?(?:score ?)?([1-3])\b"
                        r"(?! ?(?:mm|cm|per|/ ?10))"), _group)
      for field, name, words in (
          ("tubules", "Tubule formation score",
           r"tubules?(?: formation)?|glandular(?:/tubular)? differentiation"),
          ("pleomorphism", "Nuclear pleomorphism score", r"nuclear pleomorphism|nuclei"),
          ("mitoses", "Mitotic count score", r"mitos[ei]s|mitotic (?:activity|count|rate)"))],
    ("receptors_joined", "Receptors", _JOINED, _joined),
    ("receptors_for", "Receptors", _FOR, _for),
    *_receptor("er", "ER", _ER),
    ("er_percent", "ER %", _rx(_ER + _NOT_NEXT + "{0,40}?" + _PCT), _pct),
    ("er_allred", "ER Allred score", _rx(
        _ER + _NOT_NEXT_PCT + r"{0,60}?\bal[lI]red(?: score)? ?[-:=]? ?([0-8])\b(?: ?/ ?8)?"),
     _group),
    *_receptor("pr", "PR", _PR),
    ("pr_percent", "PR %", _rx(_PR + _NOT_NEXT + "{0,40}?" + _PCT), _pct),
    ("pr_allred", "PR Allred score", _rx(
        _PR + _NOT_NEXT_PCT + r"{0,60}?\bal[lI]red(?: score)? ?[-:=]? ?([0-8])\b(?: ?/ ?8)?"),
     _group),
    ("hr", "Hormone receptors", _rx(_HR + _STATUS.format(e="")), _status),
    ("her2", "HER2", _rx(_HER2 + _HER2_STATUS), _her2_status),
    ("her2", "HER2", _rx(_HER2 + _SIGN), _her2_status),
    ("her2_ihc", "HER2 IHC", _rx(_HER2 + _NOT_NEXT + "{0,60}?(?P<ihc>" + _IHC + ")"), _her2_ihc),
    ("her2_ish", "HER2 ISH", _rx(_HER2 + _NOT_NEXT + "{0,80}?" + _ISH), _her2_ish),
    ("her2_ratio", "HER2/CEP17 ratio", _rx(
        _HER2 + _NOT_NEXT + r"{0,80}?\bratio\b[^0-9<>=.;]{0,25}" + _N),
     lambda m: f"{float(m.group(1)):g}"),
    ("ki67", "Ki-67", _rx(_KI67 + _NOT_NEXT + "{0,30}?" + _PCT), _pct),
    ("ki67", "Ki-67", _rx(_KI67 + r"(?: (?:proliferation )?index)? ?[:=]? ?(low|high|"
                          r"intermediate)\b"), _group),
    ("laterality", "Laterality", _rx(
        # bilateral disease only: "bilateral" directly qualifying the disease, the word breast or
        # a histology word between ("bilateral breast carcinoma"), never a procedure or a scan
        r"\b(left|right) (?:axillary )?breast\b|\bbreast ?, ?(left|right)\b|"
        r"\b(bilateral) (?:breast )?(?:(?:invasive|infiltrating) )?(?:(?:ductal|lobular|"
        r"mammary) )?(?:carcinomas?|cancers?|tumou?rs?|malignanc(?:y|ies)|disease)\b"), _first),
    ("specimen", "Specimen", _rx(
        r"\b(modified radical mastectomy|radical mastectomy|simple mastectomy|total mastectomy|"
        r"skin[- ]sparing mastectomy|nipple[- ]sparing mastectomy|partial mastectomy|"
        r"segmental mastectomy|mastectomy|lumpectomy|wide local excision|excisional biopsy|"
        r"re-?excision|core (?:needle )?biopsy|sentinel (?:lymph )?node biopsy|"
        r"axillary (?:lymph node )?dissection)\b"), _group),
]

# rules per cancer, keyed by its name in lower case; "general" applies to every cancer. Breast
# comes from MuFFLe++; another cancer's rules need a source cited here.
RULES: dict[str, list] = {"general": GENERAL, "breast": BREAST}
# words that are a result in a report of that cancer, not a hedge: HER2 "equivocal" is one of
# the ASCO/CAP HER2 result categories (Wolff et al., J Clin Oncol 2018;36:2105-2122), with an
# IHC score between the name and the word ("HER2 2+ equivocal", "HER2 (IHC): 2+, equivocal")
NOT_HEDGE = {"breast": _rx(_HER2 + r"(?: \(IHC\))?(?: status)?(?: is)? ?[:\-]? ?"
                                   r"(?:(?:IHC|score) ?)?(?:[0-3] ?\+ ?,? ?)?\(? ?equivocal\b|"
                                   r"\bequivocal(?= ?\( ?(?:IHC ?|score ?)?[0-3] ?\+)")}
# the facts a pathology report of that cancer is expected to state; from MuFFLe++
# ``documents.missing_fields``. No list is shipped for a cancer without a cited source.
CORE = {"breast": ("Histologic type", "Grade", "Tumor size", "Margins",
                   "Lymphovascular invasion", "Lymph nodes examined", "pT", "pN", "ER", "PR",
                   "HER2", "Ki-67")}
# the core facts only a resection states (a biopsy has no margins, nodes or pT/pN), asked for
# only when a report states a resection specimen (``RESECTION``)
RESECTION_ONLY = {"breast": ("Margins", "Lymph nodes examined", "pT", "pN")}
RESECTION = _rx(r"\b(?:lumpectomy|mastectomy|(?:re-?)?excision|resection|segmentectomy|"
                r"quadrantectomy)\b")
# facts whose disagreement between reports raises no alert of its own: the Nottingham
# components follow the grade, and the grade's alert carries the discordance
NO_ALERT = {"breast": ("Tubule formation score", "Nuclear pleomorphism score",
                       "Mitotic count score")}
EARLIER = "an earlier result, disease or procedure"  # the one row a correction word turns off
# a clause said of another time, another person or what is not (yet) a result: its matches are
# set aside with why "context". (pattern, reason, scope): scope "after" covers the matches that
# come after the word in the clause, so a fact stated before it stands ("ER positive, plan
# endocrine therapy"); "clause" covers the whole clause (the other side, a past year)
CONTEXT = (
    (r"\b(?:if|unless|whether)\b", "a condition: what would hold, not what holds", "after"),
    (r"\b(?:plan(?:ned|s)?|recommend(?:s|ed|ation)?|consider(?:ed)?|scheduled|to undergo|"
     r"will undergo)\b", "a plan, not a result", "after"),
    (r"\bdifferential\b", "a differential diagnosis, not a diagnosis", "after"),
    (r"\b(?:(?:clinical|past|medical|family|personal) history|history(?: of| ?:)|h/o|hx of|"
     r"s/p|status post)", "the history: an earlier disease or another person", "after"),
    (r"\b(?:mother|father|sister|brother|daughter|son|aunt|uncle|grandmother|grandfather|niece|"
     r"nephew|cousin|relative)s?\b", "another person", "clause"),
    (r"\b(?:prior(?! to\b)|previous(?:ly)?|remote|earlier|original(?:ly)?)\b", EARLIER, "after"),
    (r"\bcontralateral\b", "the other side", "clause"),
    (r"\b(?:in|since) (?:19|20)\d\d\b|\b(?:cancer|carcinoma|dcis|diagnosed|treated) (?:in )?"
     r"(?:19|20)\d\d\b", "a year stated as when it was", "clause"),
)
_CONTEXT_RX = tuple((_rx(p), why, scope) for p, why, scope in CONTEXT)
# the words that may stand between a fact and a context word after it, so the word still covers
# the fact ("re-excision is recommended", "ER positive in the previous specimen")
_BEFORE_CONTEXT = ("", "is", "was", "are", "were", "in the", "on the", "in a", "on a")
# brackets that name a control: nothing inside them is the patient's result
_CONTROL = re.compile(r"\([^()]*\bcontrols?\b[^()]*\)", re.I)
# a correction is never context: its value is read, and is the report's value
# ("Addendum: ER is negative on repeat testing, as previously discussed")
CORRECTION = _rx(r"\b(?:addend(?:um|a)|amended|amendment|corrected|correction|revised|revision|"
                 r"in error)\b")
# hedges of a report not yet final or a leaning, besides ``HEDGE``
MORE_HEDGE = _rx(r"\b(?:pending|awaiting|to follow|to be (?:reported|determined|performed|done|"
                 r"sent|issued|confirmed|followed)|favou?r(?:s|ed|ing)?|if confirmed)\b")
LOOK_AHEAD = 120  # characters of the next clause a HER2 status's own IHC score is looked for in
# search synonyms (MuFFLe++ ``documents.SYNONYMS``), split into general and breast
SYNONYMS = {
    "general": {"lvi": ["lymphovascular", "angiolymphatic", "lymphatic"],
                "lymphovascular": ["lvi", "angiolymphatic"], "node": ["nodes"],
                "nodes": ["node"], "tumor": ["tumour"], "tumour": ["tumor"]},
    "breast": {"er": ["estrogen", "oestrogen"], "estrogen": ["er", "oestrogen"],
               "pr": ["progesterone", "pgr"], "progesterone": ["pr", "pgr"],
               "her2": ["her-2", "her 2", "erbb2", "neu", "c-erbb-2"],
               "ki67": ["ki-67", "mib-1", "mib1"], "ki-67": ["ki67", "mib-1"]},
}


def _rule_ids(group: str, rules: list) -> list[str]:
    """``breast/er``, ``breast/er#2`` ...: which rule of a group matched."""
    seen: dict[str, int] = {}
    out = []
    for field, *_ in rules:
        seen[field] = seen.get(field, 0) + 1
        out.append(f"{group}/{field}" + (f"#{seen[field]}" if seen[field] > 1 else ""))
    return out


_IDS = {group: _rule_ids(group, rules) for group, rules in RULES.items()}
# a fact name in lower case -> the rule set's own spelling of it
CANONICAL = {name.lower(): name for rules in RULES.values() for _, name, _, _ in rules}


def _why(clause: str, probe: str, a: int, b: int, lo_bound: int, hi_bound: int) -> str | None:
    """Why the match at ``a..b`` is set aside, or None. The window looks 80 characters each way
    but never past the next fact on either side (so "no LVI, Ki-67 20%" leaves Ki-67 stated)
    and never ends inside a word; ``probe`` is the clause with result words masked."""
    lo, hi = max(lo_bound, a - WINDOW), min(hi_bound, b + WINDOW)
    while lo_bound < lo < a and clause[lo - 1].isalnum() and clause[lo].isalnum():
        lo += 1
    while b < hi < hi_bound and clause[hi - 1].isalnum() and clause[hi].isalnum():
        hi -= 1
    if NEGATION.search(clause[lo:a]) or NEGATED_AFTER.search(clause[b:hi]):
        return "negated"
    if HEDGE.search(probe[lo:hi]) or MORE_HEDGE.search(probe[lo:hi]):
        return "hedged"
    return None


def _candidates(rules, ext: str, n: int) -> list[tuple]:
    """(start, end, rule id, field, [(field, name, value)], is a list) of each rule's matches
    in the clause (``ext[:n]``; ``ext`` runs on into the next clause). A list's match claims its
    span from single statements of the fields in ``CLAIMS``."""
    out = []
    for rule_id, field, name, rx, value in rules:
        for m in rx.finditer(ext, 0, n):
            v = value(m)
            if v is None or v == "":
                continue
            many = isinstance(v, list)
            out.append((m.start(), m.end(), rule_id, field, v if many else [(field, name, v)],
                        many))
    if not any(c[5] for c in out):
        return out
    # two lists that share a name: the one that starts first is the report's ("negative for
    # HER2, ER positive" is not also "HER2, ER positive")
    lists: list[tuple] = []
    for c in sorted((c for c in out if c[5]), key=lambda c: c[0]):
        if not any(x[0] < c[1] and c[0] < x[1] for x in lists):
            lists.append(c)
    out = [c for c in out if not c[5] or c in lists]
    # a joined list with another status word after it reads nothing (its claim stays)
    for c in [c for c in lists if c[3] in CHECK_AFTER and c[4]]:
        if _status_follows(ext, n, c, out):
            i = out.index(c)
            out[i] = (*c[:4], [], True)
            lists[lists.index(c)] = out[i]
    claims = [(a, b, CLAIMS.get(f, ())) for a, b, _, f, _, _ in lists]
    return [c for c in out if c[5] or not any(a < c[1] and c[0] < b and c[3] in fields
                                              for a, b, fields in claims)]


def _read(text, cancer) -> tuple[list[dict], list[dict]]:
    """(facts, set aside) of ``text`` by the general rules and ``cancer``'s."""
    if not isinstance(text, str) or not text:
        return [], []
    key = str(cancer or "").strip().lower()
    groups = ["general"] + ([key] if key in RULES and key != "general" else [])
    rules = [(rule_id, *r) for g in groups for rule_id, r in zip(_IDS[g], RULES[g], strict=True)]
    mask = NOT_HEDGE.get(key)
    sp = spans(text)
    cl = [" ".join(text[s:e].split()) for s, e in sp]
    found, aside, seen, seen_aside = [], [], set(), set()
    for i, ((start, end), clause) in enumerate(zip(sp, cl, strict=True)):
        ext = clause + (" " + cl[i + 1][:LOOK_AHEAD] if i + 1 < len(cl) else "")
        # nothing inside brackets that name a control is read: blanked, offsets kept
        if "ontrol" in ext:
            ext = _CONTROL.sub(lambda m: "(" + " " * (len(m.group()) - 2) + ")", ext)
        cands = _candidates(rules, ext, len(clause))
        if not cands:
            continue
        rc = ext[:len(clause)]  # the clause as the rules read it (controls blanked)
        correction = CORRECTION.search(rc) is not None
        # where the clause's context starts: 0 for a whole-clause word, else the first word's
        # position (a fact before it stands); None when it has none. In a correction clause the
        # earlier-result row is off, so the corrected value is read at all
        hits = [0 if scope == "clause" else h.start() for rx, why, scope in _CONTEXT_RX
                if not (correction and why == EARLIER) and (h := rx.search(rc))]
        context_at = min(hits) if hits else None
        probe = mask.sub(lambda m: " " * len(m.group()), rc) if mask else rc
        ends = sorted(c[1] for c in cands)
        starts = sorted(c[0] for c in cands)
        for a, b, rule_id, _, items, _ in cands:
            # after the word, or right before it ("re-excision recommended", "... is planned")
            if context_at is not None and (a >= context_at or any(
                    0 <= h - b <= 8 and rc[b:h].strip().lower() in _BEFORE_CONTEXT
                    for h in hits)):
                why = "context"
            else:
                k = bisect_right(ends, a)
                j = bisect_left(starts, b)
                why = _why(rc, probe, a, b, ends[k - 1] if k else 0,
                           starts[j] if j < len(starts) else len(clause))
            for field, name, v in items:
                if why is None and (name, v) not in seen:
                    seen.add((name, v))
                    found.append({"name": name, "value": v, "sentence": clause, "field": field,
                                  "rule": rule_id, "start": start, "end": end,
                                  **({"correction": True} if correction else {})})
                elif why is not None and (name, v, why) not in seen_aside:
                    seen_aside.add((name, v, why))
                    aside.append({"name": name, "value": v, "sentence": clause, "why": why})
    return found, aside


def find(text: str, cancer: str | None = None) -> list[dict]:
    """The facts ``text`` states, clause by clause, by the general rules and ``cancer``'s:
    ``{name, value, sentence, field, rule, start, end}``, the first sentence that states each
    (name, value); ``start`` and ``end`` are that sentence's offsets in ``text``. A fact read in a
    correction clause (addendum, amended, corrected, revised, in error) also has
    ``correction: True``: it is the report's value when the report states the fact twice."""
    return _read(text, cancer)[0]


def set_aside(text: str, cancer: str | None = None) -> list[dict]:
    """The matches not kept as facts: ``{name, value, sentence, why}``, ``why`` being "negated",
    "hedged" or "context" (a clause said of another person or an earlier disease, or inside a
    plan, a differential or a condition: ``CONTEXT``), once per (name, value, why)."""
    return _read(text, cancer)[1]


def read(text: str, cancer: str | None = None) -> tuple[list[dict], list[dict]]:
    """``(find(text, cancer), set_aside(text, cancer))`` in one pass over the text."""
    return _read(text, cancer)
