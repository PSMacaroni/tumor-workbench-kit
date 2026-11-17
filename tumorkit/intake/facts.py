"""Facts a report states, found by named patterns: a general set (tumor size, grade, stage, pT,
pN, margins and the closest margin, lymph nodes, lymphovascular invasion, laterality, ECOG) and
one set per cancer, keyed by its name in lower case. Each fact keeps the words it came from: its
``sentence`` and the character offsets ``start`` and ``end`` of that sentence in the text, so
``" ".join(text[start:end].split()) == sentence``. A match in a negated or hedged sentence is not
a fact; ``set_aside`` lists it with the reason. A rule match is not a pathologist's read.

The rules are adapted from MuFFLe++ ``workbench/documents.py`` (``extract``, ``_receptors``,
``_two_answers``, ``_LEGEND``) and ``imports.stated``. The precision MuFFLe++ measured on TCGA
reports was measured on its rules, not these, and is not claimed here. No staging table is used:
a stage is read only as the report writes it.

The rules run on clauses whose whitespace is collapsed to single spaces, so a pattern's spaces
are single and no run of optional whitespace can make a pattern slow.
"""

from __future__ import annotations

import re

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
CLAUSE = re.compile(r"(?<=[.!;])\s+|\n+|\bbut\b|\bhowever\b|\balthough\b|\bexcept\b", re.I)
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


# a number not read two ways: "6,500" and "2.3.4" are refused, never read as 6 or 500
_N = r"(?<![\d.,])(\d+(?:\.\d+)?)(?![\d,.]?\d)"
_PCT = r"(?<![<>≤≥\d.,\-–])(\d{1,3}(?:\.\d+)?) ?%"  # not "<1%" (a cutoff) nor "1-10%" (a range)
_ROMAN = {"I": "1", "II": "2", "III": "3", "IV": "4"}
_DIFF = {"well": "1", "moderately": "2", "poorly": "3"}
_LVI = {"present": "present", "identified": "present", "seen": "present", "positive": "present",
        "noted": "present", "absent": "absent", "not identified": "absent", "not seen": "absent",
        "negative": "absent", "indeterminate": "indeterminate"}
_KN = _rx(r"\b(\d{1,3}) ?(?:/|of) ?(\d{1,3}) (?:\w+ )?(?:lymph )?nodes?\b|"
          r"\blymph nodes?[^.()]{0,60}?\((\d{1,3}) ?/ ?(\d{1,3})\)|"
          r"\blymph nodes? ?: ?(\d{1,3}) ?(?:/|of) ?(\d{1,3}) (?:positive|involved)\b|"
          r"\blymph node status ?: ?(?:positive|negative) ?(\d{1,3}) ?/ ?(\d{1,3})")


def _grade(m):
    word = (m.group(1) or m.group(3) or "").lower()
    return _DIFF.get(word) or _ROMAN.get((m.group(2) or "").upper(), m.group(2))


def _margins(m):
    v = " ".join(m.group(1).lower().split())
    return ("negative" if v in ("free", "clear", "uninvolved", "not involved")
            else "positive" if v == "involved" else v)


def _lvi(m):
    return "absent" if m.group(1) else _LVI.get(" ".join((m.group(2) or "").lower().split()))


def _kn(i):
    """The positive (i=0) or examined (i=1) count of a "k of n" match, when k is not above n."""
    def value(m):
        k, n = next((m.group(j), m.group(j + 1)) for j in (1, 3, 5, 7) if m.group(j))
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
    return f"{m.group(1)}N{m.group(2).upper().replace('O', '0')}{m.group(3) or ''}"


GENERAL = [  # (field, name, pattern, value)
    ("size", "Tumor size", _rx(
        r"\b(?:tumou?r size|size of (?:the )?(?:invasive )?(?:tumou?r|carcinoma)|"
        r"(?:greatest|maximum|largest) dimension(?: (?:of )?invasive component)?|"
        r"(?:largest )?(?:invasive )?tumou?r measures)[^0-9.]{0,40}?" + _N +
        r" ?(?:x ?\d+(?:\.\d+)? ?){0,2}(cm|mm)\b"), _measure),
    # a grade names its system (MuFFLe++ _GRADE), so "grade 3 neutropenia" is not one; or a
    # differentiation phrase on its own
    ("grade", "Grade", _rx(
        r"\b(?:nottingham|histologic(?:al)?|elston|bloom[- ]?richardson|sbr|combined|overall|"
        r"scarff)(?: (?:combined|histologic(?:al)?|modified))* grade ?(?:\( ?1 ?, ?2 ?,? ?:? ?3 ?"
        r"\))? ?[:=]? ?(?:(well|moderately|poorly)[ -]differentiated ?)?\(? ?(?:G ?)?"
        r"(III|II|I|[1-3])?\b(?: ?(?:/|of) ?(?:III|3))?|"
        r"\b(well|moderately|poorly)[ -]differentiated\b"), _grade),
    ("pT", "pT", re.compile(r"(?<![A-Za-z])(y?p)T ?(is|[0-4xX])(mi|[a-d])?(?:\b|(?=N))"),  # case
     lambda m: f"{m.group(1)}T{m.group(2).replace('x', 'X')}{m.group(3) or ''}"),
    # pN alone, or the N that follows a pT ("pT2N1a"); OCR's letter O read as 0 ("pNO")
    ("pN", "pN", re.compile(r"(?<![A-Za-z])(y?p)N ?([0-3oOxX])(mi|[a-c])?\b"), _pn),
    ("pN", "pN", re.compile(r"(?<![A-Za-z])(y?p)T ?(?:is|[0-4xX])(?:mi|[a-d])?N ?([0-3oOxX])"
                            r"(mi|[a-c])?\b"), _pn),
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
        r"(?<![\d.,])(\d+(?:\.\d+)?) ?(cm|mm) from the (?:closest|nearest) (?:\w+ )?margin"),
     _measure),
    ("nodes_positive", "Lymph nodes positive", _rx(
        r"\b(?:lymph nodes? positive|positive lymph nodes?|(?:number of )?(?:lymph )?nodes "
        r"(?:positive|involved)|number of (?:positive|involved) (?:lymph )?nodes?)"
        r"(?: \(\w+\))? ?[:=]? ?(\d{1,3})\b(?! ?/)"), lambda m: m.group(1)),
    ("nodes_examined", "Lymph nodes examined", _rx(
        r"\b(?:lymph nodes? (?:examined|removed|identified|retrieved)|(?:number of )?"
        r"(?:lymph )?nodes examined|total (?:number of )?(?:lymph )?nodes)(?: \(\w+\))? ?[:=]? ?"
        r"(\d{1,3})\b(?! ?/)"), lambda m: m.group(1)),
    ("nodes_positive", "Lymph nodes positive", _KN, _kn(0)),
    ("nodes_examined", "Lymph nodes examined", _KN, _kn(1)),
    ("lvi", "Lymphovascular invasion", _rx(
        r"\b(no (?:evidence of )?)?(?:lympho-?vascular|lymph-?vascular|angiolymphatic|"
        r"vascular ?/ ?lymphatic|venous ?/ ?lymphatic)(?: space)? invasion ?(?:is )?[:\-]? ?"
        r"(present|absent|not identified|identified|not seen|seen|negative|positive|"
        r"indeterminate|noted)?"), _lvi),
    ("laterality", "Laterality", _rx(r"\blaterality ?[:=]? ?(left|right|bilateral)\b"), _group),
    ("ecog", "ECOG performance status", _rx(
        r"\bECOG(?: (?:PS|performance status))? ?[:=]? ?([0-4])\b(?! ?[-–] ?\d)"), _group),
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
# a status word right after the name, not a definition ("positive is defined as", "negative
# < 6.5", "positive for ER": the list form) nor a label ("NEG-HER2")
_STATUS = (r"(?: status)?(?: is| are)? ?[:\-]? ?(?P<v>positive|negative|pos|neg{e})\b"
           r"(?! ?(?:[<>=≤≥]|is defined|for\b))(?!-[A-Za-z])")
_SIGN = r" ?:? ?(?P<v>[+-])(?=[\s.,;)/]|$)"  # "ER+", "PR: -": a sign only right after the name
_JOIN = r"(?: ?(?:/|,|and|&) ?(?:{}))+"  # "ER/PR positive", "ER and PR are negative"
_POLARITY = {"pos": "positive", "neg": "negative", "+": "positive", "-": "negative"}
_LIST = r"\b(?P<v>positive|negative) (?:for|of) (?:(?:{})(?: receptors?)? ?(?:,|and|&|/|or)? ?)*"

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


def _legends(clause: str) -> list[tuple[int, int]]:
    """Where a clause holds a HER2 scoring legend (a list names two categories or more)."""
    return [m.span() for m in _LEGEND.finditer(clause)
            if not m["list"] or len({c.lower() for c in re.findall(_CAT, m["list"], re.I)}) > 1]


def _in_legend(clause: str, at: int) -> bool:
    return any(a <= at < b for a, b in _legends(clause))


def _ihc_value(m) -> str:
    if m["band"]:
        return "0 or 1+"
    return "0" if m["z"] or m["s"] == "0" else f"{m['s']}+"


def _status(m):
    v = m["v"].lower()
    return _POLARITY.get(v, v)


def _her2_window(clause: str, m) -> str:
    """What follows HER2's name in ``m``, up to the next receptor named (at most 120 characters)."""
    b = _HER2_RX.match(clause, m.start()).end()
    nxt = _ANY_RX.search(clause, b, b + 120)
    return clause[b: nxt.start() if nxt else b + 120]


def _two_answers(value: str, window: str) -> bool:
    """A HER2 status word its own IHC score argues against (MuFFLe++ ``_two_answers``):
    positive with 0 or 1+ (or 2+ unless the stretch says amplified), negative with 3+: an OCR'd
    form whose answers slid a row, a comment that runs on, "weakly positive (2+)"."""
    legends = _legends(window)
    ihc = next((s for s in _IHC_RX.finditer(window)
                if not any(a <= s.start() < b for a, b in legends)), None)
    ish = _ISH_RX.search(window)
    score = ihc and _ihc_value(ihc)
    amplified = ish is not None and (ish["a"] or ish["b"]).lower() in ("amplified", "positive")
    return bool(value == "positive" and (score in ("0", "1+", "0 or 1+") or score == "2+"
                                         and not amplified)
                or value == "negative" and score == "3+")


def _her2_status(m):
    if _in_legend(m.string, m.start("v")):
        return None
    v = _status(m)
    return None if _two_answers(v, _her2_window(m.string, m)) else v


def _her2_ihc(m):
    return None if _in_legend(m.string, m.start("ihc")) else _ihc_value(m)


def _her2_ish(m):
    v = (m["a"] or m["b"]).lower()
    return "amplified" if v in ("amplified", "positive") else "not amplified"


def _receptor(field: str, name: str, rx: str, others: str) -> list:
    """A receptor's status rules: the word after its name, a sign, a joined list, and
    "positive for ER and PR"."""
    status = _STATUS.format(e="")
    return [(field, name, _rx(rx + status), _status),
            (field, name, _rx(rx + _SIGN), _status),
            (field, name, _rx(rx + _JOIN.format(others) + status), _status),
            (field, name, _rx(_LIST.format(others) + rx), _status)]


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
        r"\btotal score ?[:=]? ?([3-9]) ?/ ?9"), _first),
    *[(field, name, _rx(rf"\b(?:{words})(?: score)? ?[:=]? ?(?:score ?)?([1-3])\b"
                        r"(?! ?(?:mm|cm|per|/ ?10))"), _group)
      for field, name, words in (
          ("tubules", "Tubule formation score",
           r"tubules?(?: formation)?|glandular(?:/tubular)? differentiation"),
          ("pleomorphism", "Nuclear pleomorphism score", r"nuclear pleomorphism|nuclei"),
          ("mitoses", "Mitotic count score", r"mitos[ei]s|mitotic (?:activity|count|rate)"))],
    *_receptor("er", "ER", _ER, f"{_PR}|{_HER2}"),
    ("er_percent", "ER %", _rx(_ER + _NOT_NEXT + "{0,40}?" + _PCT), _pct),
    ("er_allred", "ER Allred score", _rx(
        _ER + _NOT_NEXT_PCT + r"{0,60}?\bal[lI]red(?: score)? ?[-:=]? ?([0-8])\b(?: ?/ ?8)?"),
     _group),
    *_receptor("pr", "PR", _PR, f"{_ER}|{_HER2}"),
    ("pr_percent", "PR %", _rx(_PR + _NOT_NEXT + "{0,40}?" + _PCT), _pct),
    ("pr_allred", "PR Allred score", _rx(
        _PR + _NOT_NEXT_PCT + r"{0,60}?\bal[lI]red(?: score)? ?[-:=]? ?([0-8])\b(?: ?/ ?8)?"),
     _group),
    ("hr", "Hormone receptors", _rx(_HR + _STATUS.format(e="")), _status),
    ("her2", "HER2", _rx(_HER2 + _HER2_STATUS), _her2_status),
    ("her2", "HER2", _rx(_HER2 + _SIGN), _her2_status),
    ("her2", "HER2", _rx(_LIST.format(f"{_ER}|{_PR}") + _HER2), _status),
    ("her2_ihc", "HER2 IHC", _rx(_HER2 + _NOT_NEXT + "{0,40}?(?P<ihc>" + _IHC + ")"), _her2_ihc),
    ("her2_ish", "HER2 ISH", _rx(_HER2 + _NOT_NEXT + "{0,80}?" + _ISH), _her2_ish),
    ("her2_ratio", "HER2/CEP17 ratio", _rx(
        _HER2 + _NOT_NEXT + r"{0,80}?\bratio\b[^0-9<>=.;]{0,25}" + _N),
     lambda m: f"{float(m.group(1)):g}"),
    ("ki67", "Ki-67", _rx(_KI67 + _NOT_NEXT + "{0,30}?" + _PCT), _pct),
    ("ki67", "Ki-67", _rx(_KI67 + r"(?: (?:proliferation )?index)? ?[:=]? ?(low|high|"
                          r"intermediate)\b"), _group),
    ("laterality", "Laterality", _rx(r"\b(left|right) (?:axillary )?breast\b|"
                                     r"\bbreast ?, ?(left|right)\b"), _first),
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
# the ASCO/CAP HER2 result categories (Wolff et al., J Clin Oncol 2018;36:2105-2122)
NOT_HEDGE = {"breast": _rx(_HER2 + r"(?: status)?(?: is)? ?[:\-]? ?equivocal\b")}
# the facts a pathology report of that cancer is expected to state; from MuFFLe++
# ``documents.missing_fields``. No list is shipped for a cancer without a cited source.
CORE = {"breast": ("Histologic type", "Grade", "Tumor size", "Margins",
                   "Lymphovascular invasion", "Lymph nodes examined", "pT", "pN", "ER", "PR",
                   "HER2", "Ki-67")}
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


def _read(text, cancer) -> tuple[list[dict], list[dict]]:
    """(facts, set aside) of ``text`` by the general rules and ``cancer``'s."""
    if not isinstance(text, str) or not text:
        return [], []
    key = str(cancer or "").strip().lower()
    groups = ["general"] + ([key] if key in RULES and key != "general" else [])
    rules = [(rule_id, *r) for g in groups for rule_id, r in zip(_IDS[g], RULES[g], strict=True)]
    mask = NOT_HEDGE.get(key)
    found, aside, seen, seen_aside = [], [], set(), set()
    for start, end in spans(text):
        clause = " ".join(text[start:end].split())
        probe = mask.sub(lambda m: " " * len(m.group()), clause) if mask else clause
        hedged = HEDGE.search(probe) is not None
        for rule_id, field, name, rx, value in rules:
            for m in rx.finditer(clause):
                v = value(m)
                if not v:
                    continue
                why = stated(clause, m, hedged)
                if why is None and (name, v) not in seen:
                    seen.add((name, v))
                    found.append({"name": name, "value": v, "sentence": clause, "field": field,
                                  "rule": rule_id, "start": start, "end": end})
                elif why is not None and (name, v, why) not in seen_aside:
                    seen_aside.add((name, v, why))
                    aside.append({"name": name, "value": v, "sentence": clause, "why": why})
    return found, aside


def find(text: str, cancer: str | None = None) -> list[dict]:
    """The facts ``text`` states, clause by clause, by the general rules and ``cancer``'s:
    ``{name, value, sentence, field, rule, start, end}``, the first sentence that states each
    (name, value); ``start`` and ``end`` are that sentence's offsets in ``text``."""
    return _read(text, cancer)[0]


def set_aside(text: str, cancer: str | None = None) -> list[dict]:
    """The matches a negation or a hedge set aside: ``{name, value, sentence, why}`` with
    ``why`` "negated" or "hedged", once per (name, value, why)."""
    return _read(text, cancer)[1]


def read(text: str, cancer: str | None = None) -> tuple[list[dict], list[dict]]:
    """``(find(text, cancer), set_aside(text, cancer))`` in one pass over the text."""
    return _read(text, cancer)
