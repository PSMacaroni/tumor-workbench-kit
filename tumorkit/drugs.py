"""Drug names, their aliases, classes and regimen acronyms, shared by the workbenches that read
treatments (treatment lines, sequencing, ctDNA, evolution, documents), so each reads a drug in a
record's text one way. The data is in ``tumorkit.drugs_data``; docs/drugs.md says how to add to it.

What was checked, truthfully: the generic names are base names (no salt), lower case, written
from the builder's knowledge of the NCI Thesaurus and NCI Drug Dictionary spellings (NCI EVS,
CC BY 4.0), not rechecked against the Thesaurus one by one. On 2026-11-16 four recent names were
looked up on the web: obecabtagene autoleucel and datopotamab deruxtecan in the NCI Drug
Dictionary, afamitresgene autoleucel and zanidatamab on FDA and drug-reference pages. The
regimens checked on cancer.gov's drug-combination pages are listed beside
``drugs_data.REGIMENS``. Class names follow the NCI Thesaurus class terms where it has one; the
members are the builder's reading, not rechecked. Nothing is taken from HemOnc, ATC or RxNorm.

Data is keyed by the cancer's name in lower case, or ``general`` for what holds for every cancer;
a function given a cancer reads ``general`` and that cancer's rows. The list is not exhaustive:
a name not found means "not recognised here", never "not named in the record". Finding a name says
the record names that drug, nothing more: nothing here suggests a treatment or says what a drug
is for or how it is given.

How text is read (``read``), in short (docs/drugs.md has it in full):

- Whole words, case-insensitive, longest name first ("trastuzumab deruxtecan" before
  "trastuzumab", "nab-paclitaxel" before "paclitaxel"). A space and a hyphen inside a name are
  the same ("nab paclitaxel", "Trastuzumab-deruxtecan", "5 FU", "R CHOP"); a hyphen between two
  names reads both ("Carboplatin-Paclitaxel").
- A biologic's FDA suffix of a hyphen and four letters is part of its name ("bevacizumab-awwb"),
  unless the four letters are a name the list holds ("Rituximab-CHOP").
- A regimen acronym of four letters or more may carry a number ("FOLFOX6", "R-CHOP21"); "R",
  "R-" or "R " before one adds rituximab ("RCHOP", "R-DHAP"), "D-" or "Dara-" daratumumab
  ("D-VRd"). "R" written straight onto the acronym counts only before four letters or more.
- A short acronym (three letters or fewer) or one that is an ordinary word (CHOP, EPOCH, BEAM) is
  read only when it is the whole of its stretch of text, or everything else in the stretch is a
  schedule, cycle, setting, course or trial word ("AC x4", "Adjuvant AC", "Control arm AC q3w").
  A stretch ends at ``+ / , ; : ( ) [ ]``, a full stop (not after Dr, Mr, Mrs, Ms, Prof), "and",
  "plus", "with", "then" or "followed by"; an acronym in brackets is judged with the words just
  before them, unless the bracket holds a cycle word or doses or a chemotherapy word stands
  before it. An anticancer agent beside the acronym does not stop it ("Rituximab CHOP",
  "Docetaxel AC"), nor does a drug given alongside with a cycle word or doses ("AC x4 Neulasta");
  a number, unit, dose, route, dosing frequency, course word other than chemotherapy, or any
  other word does ("MAP 65", "VAC therapy", "Capecitabine BID AC"). Numbers right after it are
  its doses only when they are as many as its anticancer agents ("AC 60/600 mg/m2", not "ICE
  8/10"). A refused acronym stays in ``rest`` with its numbers ("MAP 65"). PRN and HS are timing
  where their stretch names a drug; AC and PC only in a prescription's stretch (a drug with a
  frequency, a route or a dose in mg: "Ondansetron 8 mg PO AC").
- The drugs in ``drugs_data.ALONGSIDE`` (corticosteroids, folinic acid, antiemetics, growth
  factors, bone agents, mesna and the like) are never agents, whether written out or named by a
  regimen acronym: FOLFOX reads as fluorouracil and oxaliplatin, with leucovorin alongside. This
  is how the kit counts them, not what they do (a corticosteroid is part of the treatment in
  myeloma and lymphoma regimens): it makes a regimen written two ways read the same, and keeps a
  premedication or a bone agent from starting a line of therapy. ``classes`` reads both.
- An alias in ``drugs_data.PARTNERED_ALIASES`` is read only where it is joined to its partner
  by + / , a hyphen or "and", and no score follows it: "ipi" is ipilimumab in "ipi/nivo" and
  nothing in "IPI score 3", "Nivolumab (IPI 2)" or "Nivolumab, IPI: 3"; "LV" is leucovorin in
  "5FU/LV".
- A liposomal product is never read as the plain drug: the ones the list holds are names of
  their own (also past a bracket or a salt word), a formulation word beside another drug keeps
  the phrase in ``rest``, and so does "non" before one ("Non-liposomal doxorubicin"). Every dash
  character is read as a hyphen.
"""

from __future__ import annotations

import bisect
import re
from functools import cache, lru_cache

from tumorkit import drugs_data as data
from tumorkit.model import PatientFile, by_date, is_date

NAMES = {"general": data.GENERIC}
# class -> its members. The first seven rows are MuFFLe++ evolution.CLASSES (which holds
# workbench/genomics.AROMATASE_INHIBITORS as its "aromatase inhibitor" row); a name held before
# v0.2 keeps exactly the classes it had then. Each class has a one-line definition in DEFINITIONS.
CLASSES = {"general": data.CLASSES}
DEFINITIONS = data.DEFINITIONS
ALIASES = data.ALIASES
REGIMENS = data.REGIMENS
# the classes that count as endocrine therapy, by cancer (read with ENDOCRINE.get(cancer, ()):
# a cancer with no row has none). Breast: MuFFLe++ evolution.ENDOCRINE; the endocrine therapies
# of HR-positive breast cancer in Burstein et al., ASCO guideline update, J Clin Oncol
# 2021;39:3959-3977, doi 10.1200/JCO.21.01392 (PMID 34324367). It leaves out ovarian function
# suppression. Another cancer means something else (prostate: androgen deprivation).
ENDOCRINE = {"breast": ("aromatase inhibitor", "SERM", "SERD")}

# where a stretch of text ends: a separator, a full stop that is not a decimal point (nor the one
# after a title), a plus sign that does not join two numbers (7+3), a slash that does not join two
# numbers (60/600) or a unit (mg/m2, mg/kg)
_UNIT_AFTER = r"(?:m2|kg|day|d)\b"
_SEP = re.compile(r"(?<![0-9])\+|\+(?![0-9])|[,;:()\[\]]"
                  rf"|(?<![0-9])/(?!{_UNIT_AFTER})|/(?![0-9]|{_UNIT_AFTER})|"
                  + "".join(rf"(?<!\b{t})" for t in data.TITLES) + r"\.(?![0-9])", re.I)
# the numbers right after a short acronym, read as its doses when there are as many of them as
# the regimen has anticancer agents (AC 60/600, ICE 5000/400/100)
_DOSES = re.compile(r"[ \t]*([0-9]+(?:\.[0-9]+)?(?:[ \t]*/[ \t]*[0-9]+(?:\.[0-9]+)?)*)"
                    r"(?![0-9.]|[ \t]*/[ \t]*[0-9])")
_PARTNER_JOIN = re.compile(data.PARTNER_JOIN, re.I)
_SCORE_AFTER = re.compile(r"[ \t]*[:=(][ \t]*([\w-]+)")
_FORMS = "|".join(data.FORMULATIONS)
_SALTS = "|".join(w for w, why in data.NOT_DRUG_WORDS.items()
                  if why == "a salt written after a drug's base name")
_FORMULATION_BEFORE = re.compile(rf"(non[\s-]*)?({_FORMS})[\s-]+$", re.I)
_FORMULATION_AFTER = re.compile(rf"[\s-]+(?:(?:{_SALTS})[\s-]+)?({_FORMS})\b", re.I)
_NON_BEFORE = re.compile(r"\bnon[\s-]*$", re.I)
_BRACKETED_FORM = re.compile(rf"\(({_FORMS})\)", re.I)
_ISOTOPE = re.compile(r"\[([0-9]{2,3}[A-Za-z]{1,2})\]")  # [177Lu]: an isotope in brackets
# every dash a record may write is read as a hyphen: hyphen, non-breaking hyphen, figure dash,
# en dash, em dash, horizontal bar, minus sign, small and full-width hyphen-minus
_DASHES = str.maketrans(dict.fromkeys("\u2010\u2011\u2012\u2013\u2014\u2015\u2212\ufe63\uff0d",
                                      "-"))
_JOINS = re.compile(r"\b(?:and|plus|with|then|followed\s+by)\b", re.I)
# a word: what lies between spaces, separators and quotes (typographic ones too); numbers joined
# by a slash are one word (60/600, 10/12/2026)
_TOKEN = re.compile("[0-9]{1,2}\\+[0-9]{1,2}|[0-9]+(?:\\.[0-9]+)?(?:/[0-9]+(?:\\.[0-9]+)?)+"
                    "|[^\\s+/,;:()\\[\\]&\"\u201c\u201d\u2018\u2019\u00ab\u00bb]+")
_LABEL = re.compile(data.ARM_LABEL)
_SHAPES = tuple((re.compile(p), why) for p, why in data.NOT_DRUG_SHAPES)
_CODE, _NUMBERS = (re.compile(p) for p, _ in data.KEPT_SHAPES)
_ALONGSIDE = frozenset(data.ALONGSIDE)
_SHOWN_PREFIX = {"rituximab": "R-", "daratumumab": "D-"}
UNREAD, READ, BESIDE = "unread", "read", "beside a regimen"


def _key(cancer) -> str:
    return cancer.strip().lower() if isinstance(cancer, str) else ""


def _canon(name: str) -> str:
    """A name compared without case, with any run of spaces and hyphens as one space."""
    return re.sub(r"[\s-]+", " ", name.lower()).strip()


_REGIMEN_KEYS = {_canon(k): k for k in REGIMENS}


@cache
def _tables(cancer: str) -> tuple[re.Pattern, dict, dict, dict, list]:
    """The name pattern, the table of every name (name -> (components, kind, guarded, as
    shown)), each name's compared form, the classes of each generic name, and the partnered
    aliases' patterns, for ``general`` and ``cancer``. Built once per cancer the data holds a row
    for."""
    by_name: dict[str, set] = {}
    for key in ("general", cancer):
        for cls, members in CLASSES.get(key, {}).items():
            for name in members:
                by_name.setdefault(name, set()).add(cls)
    generics = set(by_name)
    for key in ("general", cancer):
        generics.update(NAMES.get(key, ()))
    table = {n: ((n,), "generic", False, n) for n in generics}
    table.update({a: ((g,), "alias", False, a) for a, g in ALIASES.items()})
    table.update({k.lower(): (parts, "regimen",
                              len(k) <= 3 or k.lower() in data.WORD_REGIMENS, k)
                  for k, parts in REGIMENS.items()})
    canon = {_canon(n): n for n in table}
    # an alias read only beside its partner: in the table, not in the pattern or ``canon``
    partnered = []
    for alias, (generic, partner) in data.PARTNERED_ALIASES.items():
        table[alias] = ((generic,), "alias", True, alias)  # guarded as a short acronym is
        partnered.append((re.compile(rf"\b{re.escape(alias)}\b", re.I), alias, partner))
    biologic = set(data.BIOLOGIC)
    # four letters after a biologic's hyphen are its suffix unless they begin a name the list
    # holds ("Rituximab-Bend", "Trastuzumab-Pert" keep their four letters in rest)
    four = "|".join(sorted({n[:4] for n in table if re.match("[a-z]{4}", n)}))
    suffix = rf"(?:-(?!(?:{four})\b)[a-z]{{4}}\b)?"
    number = r"(?:-?[0-9]{1,3})?"

    def alternative(name: str) -> str:
        parts, kind = table[name][:2]
        out = r"[\s-]+".join(map(re.escape, re.split(r"[\s-]+", name)))
        if kind == "regimen":
            return out + (number if len(name) > 3 else "")
        return out + (suffix if parts[0] in biologic else "")

    # grouped by first character (every name starts with a letter or digit), longest first in
    # each group, so a position is tried against one group rather than every name
    groups: dict[str, list] = {}
    for n in sorted(set(table) - set(data.PARTNERED_ALIASES), key=len, reverse=True):
        groups.setdefault(n[0], []).append(alternative(n)[1:])
    names = "|".join(f"{c}(?:{'|'.join(rest)})" for c, rest in groups.items())
    regimens = sorted((n for n in table if table[n][1] == "regimen"), key=len, reverse=True)
    every = "|".join(alternative(n) for n in regimens)
    long = "|".join(alternative(n) for n in regimens if len(n) > 3)
    prefixed = rf"(?:r[\s-]|d-|dara-)(?:{every})|r(?:{long})"
    return re.compile(rf"\b(?:{names}|{prefixed})\b", re.I), table, canon, by_name, partnered


def _rows(cancer) -> tuple[re.Pattern, dict, dict, dict, list]:
    key = _key(cancer)
    return _tables(key if key in NAMES or key in CLASSES else "")


def _base(c: str, table: dict, canon: dict):
    """The table key of compared name ``c``: as it is, with a biologic's four-letter suffix taken
    off, or a regimen's number taken off; else None."""
    if c in canon:
        return canon[c]
    m = re.fullmatch(r"(.+) ([a-z]{4})", c)
    if m and m.group(1) in canon and not any(n.startswith(m.group(2)) for n in canon):
        parts = table[canon[m.group(1)]][0]
        if len(parts) == 1 and parts[0] in data.BIOLOGIC:
            return canon[m.group(1)]
    m = re.fullmatch(r"(.+?) ?([0-9]{1,3})", c)
    if m and m.group(1) in canon and table[canon[m.group(1)]][1] == "regimen":
        return canon[m.group(1)]
    return None


def _lookup(name: str, table: dict, canon: dict):
    """(table key, drugs a prefix adds) for a matched name, or None."""
    c = _canon(name)
    key = _base(c, table, canon)
    if key:
        return key, ()
    for prefix in sorted(data.REGIMEN_PREFIXES, key=len, reverse=True):
        if c.startswith(prefix):
            key = _base(c[len(prefix):].lstrip(), table, canon)
            if key and table[key][1] == "regimen":
                return key, (data.REGIMEN_PREFIXES[prefix],)
    return None


def _beside(why: str) -> bool:
    return any(why == b or why.startswith(b + " (") for b in data.BESIDE_A_REGIMEN)


@lru_cache(maxsize=4096)  # a record repeats its words; the verdict depends on the word alone
def _verdict(word: str) -> tuple[str, str]:
    """(whether a word, lower case, is unread, read as no drug, or read as a word that may stand
    beside a short regimen acronym; the reason, "" when there is none)."""
    if not any(ch.isalnum() for ch in word):
        return BESIDE, ""
    why = data.NOT_DRUG_WORDS.get(word)
    if why is not None:
        return (BESIDE if _beside(why) else READ), why
    if _CODE.fullmatch(word) and word.split("-")[1] not in data.NOT_DRUG_WORDS:
        return UNREAD, ""  # a drug code the list does not hold (10-mg is a dose, not a code)
    if _NUMBERS.fullmatch(word):
        return UNREAD, ""  # 7+3
    for shape, why in _SHAPES:
        if shape.fullmatch(word):
            return (BESIDE if _beside(why) else READ), why
    return UNREAD, ""


def _words(text: str, at: int, to: int) -> list[tuple[str, str, str]]:
    """The words of text[at:to], each with its verdict and reason; a lone c, d, q or x before a
    number, "arm" before a label and the pairs of ``NOT_DRUG_PAIRS`` are read as two words."""
    words = [w for w in (w.strip("-.'*") for w in _TOKEN.findall(text, at, to)) if w]
    out, k = [], 0
    while k < len(words):
        word = words[k].lower()
        after = words[k + 1].lower() if k + 1 < len(words) else ""
        pair = data.NOT_DRUG_PAIRS.get((word, after))
        if word in data.BEFORE_A_NUMBER and after[:1].isdigit():
            pair = data.SCHEDULE + " (x 6, q 3 weeks, D 1)"
        elif word == "arm" and _LABEL.fullmatch(after):
            pair = data.NOT_DRUG_WORDS["arm"]  # Arm A, Arm 2b
        if pair:
            verdict = BESIDE if _beside(pair) else READ
            out += [(words[k], verdict, pair), (words[k + 1], verdict, pair)]
            k += 2
        else:
            out.append((words[k], *_verdict(word)))
            k += 1
    return out


def _gaps(start: int, end: int, found: list):
    """The spans of text[start:end] between the names ``found``."""
    at = start
    for f in found:
        yield at, f[0]
        at = f[1]
    yield at, end


def _prescription(text: str, start: int, end: int, found: list) -> bool:
    """Whether text[start:end] reads as a prescription: a dosing frequency, a route, or a dose in
    mg that is not per square metre ("8 mg PO", "BID")."""
    words = [(w.lower(), why) for at, to in _gaps(start, end, found)
             for w, _, why in _words(text, at, to)]
    for k, (word, why) in enumerate(words):
        after = words[k + 1][0] if k + 1 < len(words) else ""
        if why in data.PRESCRIPTION_REASONS:
            return True
        if (word == "mg" or re.fullmatch(r"[0-9.]+mg", word)) and after != "m2":
            return True
    return False


def _runs(text: str, start: int, end: int, found: list, refused: set,
          held: list) -> list[list[str]]:
    """The unread words of text[start:end], as runs of neighbours: a name or a word that is read
    ends a run, and each phrase ``held`` (a drug beside a formulation word) is a run of its own.
    PRN and HS are timing where the stretch names a drug (``found`` is not empty); AC and PC
    only in a prescription's stretch. A short acronym the guard refused (``refused``, lower case)
    stays unread with the numbers after it ("MAP 65", "EC 10/12/2026")."""
    runs, prescription = [], None
    items = sorted([(s, e, False) for s, e, *_ in found] + [(s, e, True) for s, e in held])
    for (at, to), item in zip(_gaps(start, end, items), [*items, None], strict=True):
        run, keep = [], False
        for word, verdict, _ in _words(text, at, to):
            low = word.lower()
            if low in data.TIMING:
                if low in data.TIMING_IN_A_PRESCRIPTION:
                    if prescription is None:
                        prescription = bool(found) and _prescription(text, start, end, found)
                    verdict = READ if prescription else UNREAD
                else:
                    verdict = READ if found else UNREAD
            elif keep and low[:1].isdigit():
                verdict = UNREAD
            if verdict == UNREAD:
                run.append(word)
            elif run:
                runs.append(run)
                run = []
            keep = verdict == UNREAD and (low in refused or (keep and low[:1].isdigit()))
        if run:
            runs.append(run)
        if item and item[2]:
            runs.append(re.sub(r"[()]", " ", text[item[0]:item[1]]).split())
    return runs


def _pieces(text: str, found: list):
    """The stretches of text between separators; a separator inside a name (5-FU/LV) is none."""
    at, j = 0, 0
    for m in _SEP.finditer(text):
        while j < len(found) and found[j][1] <= m.start():
            j += 1
        if j < len(found) and found[j][0] <= m.start():
            continue
        yield at, m.start()
        at = m.end()
    yield at, len(text)


def _dose_end(text: str, f: tuple, table: dict):
    """Where a short acronym's doses end, when the numbers right after it are as many as the
    regimen has anticancer agents (AC 60/600, ICE 5000/400/100); else None."""
    parts, kind = table[f[2]][:2]
    if kind != "regimen":
        return None
    m = _DOSES.match(text, f[1])
    agents = sum(p not in _ALONGSIDE for p in f[3] + parts)
    return m.end() if m and m.group(1).count("/") + 1 == agents else None


def _alone(text: str, s0: int, e0: int, names: list, table: dict, dosed: bool = False) -> bool:
    """Whether a short acronym may stand in text[s0:e0] beside ``names`` (their spans include
    any doses): every other word is a schedule, cycle, setting, chemotherapy or trial word (or a
    dose unit beside doses), and a drug given alongside is named only with such a word or doses
    ("AC x4 Neulasta", never "Dexamethasone AC"). An anticancer agent does not stop it."""
    words = [(w.lower(), v, why) for at, to in _gaps(s0, e0, names)
             for w, v, why in _words(text, at, to)]
    if not all(v == BESIDE or (dosed and w in data.DOSE_UNITS) for w, v, _ in words):
        return False
    alongside = any(not table[f[2]][2] and table[f[2]][1] != "regimen"
                    and table[f[2]][0][0] in _ALONGSIDE for f in names)
    return not alongside or dosed or any(v == BESIDE and why for _, v, why in words)


def _guard(text: str, start: int, end: int, found: list, table: dict,
           context: bool = True) -> list:
    """The names of a piece without the short acronyms that do not stand alone (see the module
    docstring). ``context`` is False when the piece is in brackets and neither it nor the words
    before them let it stand ("Mean arterial pressure (MAP)")."""
    cuts = [start]
    for m in _JOINS.finditer(text, start, end):
        cuts += [m.start(), m.end()]
    cuts.append(end)
    keep, j = [], 0
    for s0, e0 in zip(cuts[::2], cuts[1::2], strict=True):
        names = []
        while j < len(found) and found[j][0] < e0:
            if found[j][0] >= s0:
                names.append(found[j])
            j += 1
        if not any(table[f[2]][2] for f in names):
            keep += names
            continue
        ends = {f: _dose_end(text, f, table) for f in names if table[f[2]][2]}
        spans = [(f[0], ends.get(f) or f[1], *f[2:]) for f in names]
        alone = context and _alone(text, s0, e0, spans, table, any(ends.values()))
        keep += [f for f in names if alone or not table[f[2]][2]]
    return keep


def _bracket_context(text: str, start: int, end: int, inside: list, before, table) -> bool:
    """Whether an acronym in brackets may be read: the bracket holds a cycle or schedule word or
    doses ("Breast cancer (AC x4)"), a chemotherapy word stands before it ("Received chemo
    (AC)"), or the words before it would let it stand themselves ("Docetaxel (AC)")."""
    if before is None or text[start - 1:start] != "(":
        return True
    if any(why.startswith(data.SCHEDULE) for at, to in _gaps(start, end, inside)
           for _, _, why in _words(text, at, to)):
        return True
    if any(_dose_end(text, f, table) for f in inside if table[f[2]][2]):
        return True
    bs, be, names = before
    if any(why == data.CHEMO for at, to in _gaps(bs, be, names)
           for _, _, why in _words(text, at, to)):
        return True
    return _alone(text, bs, be, names, table)


def _plainly(text: str, m: re.Match, key: str, table: dict):
    """How a matched drug name reads: (key, start, end), the key a liposomal generic when a
    formulation word beside the plain drug makes it one ("Irinotecan hydrochloride liposome");
    ("held", start, end) for a phrase kept whole in rest ("Liposomal cytarabine", "Non-liposomal
    doxorubicin"); None for an alias written with a space where the words around it make it
    something else ("Week 5 FU visit", "Weeks 1-5 FU")."""
    lo = max(0, m.start() - 40)
    if table[key][1] != "regimen":
        if _NON_BEFORE.search(text, lo, m.start()):
            return "held", _NON_BEFORE.search(text, lo, m.start()).start(), m.end()
        before = _FORMULATION_BEFORE.search(text, lo, m.start())
        after = _FORMULATION_AFTER.match(text, m.end())
        if before or after:
            word = (before.group(2) if before else after.group(1)).lower()
            s, e = (before.start(), m.end()) if before else (m.start(), after.end())
            if before and before.group(1):
                return "held", s, e
            parts = table[key][0]
            target = data.FORMULATION_GENERICS.get(parts[0]) if len(parts) == 1 else None
            if target and word in target[1]:
                return target[0], s, e
            return "held", s, e
    stops = data.SPACED_FORM_STOPS.get(key)
    if stops and "-" not in m.group():
        before_words = re.findall(r"[\w-]+", text[lo:m.start()])
        after = re.match(r"\W*([\w-]+)", text[m.end():m.end() + 20])
        if ((before_words and before_words[-1].lower() in stops[0])
                or (after and after.group(1).lower() in stops[1])
                or re.search(r"[0-9][ \t]*-[ \t]*$", text[lo:m.start()])):
            return None
    return key, m.start(), m.end()


def _with_partners(text: str, found: list, table: dict, partnered: list) -> list:
    """``found`` with each partnered alias that is joined to its partner (ipi/nivo, 5FU/LV) and
    is not a score ("Nivolumab, IPI: 3", "Nivolumab, IPI (high)")."""
    out = list(found)
    for alias_pattern, alias, partner in partnered:
        partners = [f for f in found if partner in table[f[2]][0] + f[3]]
        starts = [f[0] for f in partners]
        for m in alias_pattern.finditer(text) if partners else ():
            score = _SCORE_AFTER.match(text, m.end())
            if score and (score.group(1)[:1].isdigit()
                          or score.group(1).lower() in data.SCORE_WORDS):
                continue
            k = bisect.bisect(starts, m.start())  # the partner names just before and after it
            if ((k and _PARTNER_JOIN.fullmatch(text, partners[k - 1][1], m.start()))
                    or (k < len(partners) and _PARTNER_JOIN.fullmatch(text, m.end(),
                                                                      partners[k][0]))):
                out.append((m.start(), m.end(), alias, ()))
    return sorted(out)


def read(text, cancer: str = "") -> dict:
    """What ``text`` names, as a dict:

    - ``agents``: the anticancer agents' generic names, each once, in the order they first
      appear; an alias reads as its generic name, a regimen acronym as its components in its own
      order;
    - ``alongside``: the drugs of ``drugs_data.ALONGSIDE`` named, written out or by a regimen
      acronym (FOLFOX's leucovorin, CHOP's prednisone), never among the agents;
    - ``regimens``: the acronyms found, as usually written ("R-DHAP" for "R DHAP");
    - ``aliases``: each alias found, lower case, with the generic name it was read as;
    - ``rest``: the words not read as a drug, a regimen, a dose, a unit, or a schedule, route,
      form, joining, course or trial word, as a list of parts as written, one per run of
      neighbouring words ("Drugx followed by Drugy" gives two); [] when everything was read.

    Anything that is not text reads as nothing."""
    out = {"agents": [], "alongside": [], "regimens": [], "aliases": {}, "rest": []}
    if not isinstance(text, str):
        return out
    # each change keeps the text's length, so every offset still points into it as written
    text = text.replace("²", "2").translate(_DASHES)
    text = _BRACKETED_FORM.sub(lambda m: f" {m.group(1)} ", text)  # Doxorubicin (liposomal)
    text = _ISOTOPE.sub(lambda m: f" {m.group(1)}-", text)  # [177Lu]Lu-PSMA-617
    pattern, table, canon, _, partnered = _rows(cancer)
    found, held = [], []
    for m in pattern.finditer(text):
        hit = _lookup(m.group(), table, canon)
        plain = _plainly(text, m, hit[0], table) if hit else None
        if plain is None or (held and m.start() < held[-1][1]):
            continue
        if plain[0] == "held":
            held.append(plain[1:])
        else:
            found.append((plain[1], plain[2], plain[0], hit[1]))
    found = _with_partners(text, found, table, partnered)
    kept, i, h, before = [], 0, 0, None
    for start, end in _pieces(text, found):
        inside, held_in = [], []
        while i < len(found) and found[i][0] < end:
            inside.append(found[i])
            i += 1
        while h < len(held) and held[h][0] < end:
            held_in.append(held[h])
            h += 1
        guarded = [f for f in inside if table[f[2]][2]]
        if guarded:
            context = _bracket_context(text, start, end, inside, before, table)
            inside = _guard(text, start, end, inside, table, context)
        stood = set(inside)
        refused = {text[f[0]:f[1]].lower() for f in guarded if f not in stood}
        kept += inside
        out["rest"] += [" ".join(r) for r in _runs(text, start, end, inside, refused, held_in)]
        before = (start, end, inside)
    agents, alongside, regimens = [], [], []
    for _, _, k, extra in kept:
        parts, kind, _, shown = table[k]
        if kind == "regimen":
            regimens.append(_SHOWN_PREFIX[extra[0]] + shown if extra else shown)
        elif kind == "alias":
            out["aliases"][k] = parts[0]
        for drug in extra + parts:
            (alongside if drug in _ALONGSIDE else agents).append(drug)
    out["agents"] = list(dict.fromkeys(agents))
    out["alongside"] = list(dict.fromkeys(alongside))
    out["regimens"] = list(dict.fromkeys(regimens))
    return out


def agents(text, cancer: str = "") -> list[str]:
    """The drug names ``text`` contains, lower case, each once, in the order they first appear;
    an alias reads as its generic name and a regimen as its components. A drug given alongside
    (``drugs_data.ALONGSIDE``) is never one of them (see ``read``). Anything that is not text
    gives []."""
    return read(text, cancer)["agents"]


def classes(text, cancer: str = "") -> set[str]:
    """The classes of the agents and of the drugs given alongside that ``text`` names (a drug
    with no class here adds none): "Denosumab" gives bone-modifying agent."""
    by_name = _rows(cancer)[3]
    r = read(text, cancer)
    return {c for name in r["agents"] + r["alongside"] for c in by_name.get(name, ())}


def _hit(name):
    _, table, canon, _, _ = _rows("")
    return (_lookup(name, table, canon), table) if isinstance(name, str) else (None, table)


def known(name) -> bool:
    """Whether ``name`` is a generic name or an alias the list holds (a regimen is not a drug
    name: see ``regimen``)."""
    hit, table = _hit(name)
    return hit is not None and not hit[1] and table[hit[0]][1] != "regimen"


def alias_of(name) -> str | None:
    """The generic name an alias stands for; None for a generic name or a name not held."""
    hit, _ = _hit(name)
    return ALIASES.get(hit[0]) if hit else None


def regimen(acronym) -> tuple | None:
    """The components of a regimen acronym as the data writes it, in its own order, or None."""
    key = _REGIMEN_KEYS.get(_canon(acronym)) if isinstance(acronym, str) else None
    return REGIMENS[key] if key else None


def on(file: PatientFile, day) -> list:
    """The active treatment entries given on ``day`` (an ISO date), in date order: started on or
    before it and not stopped before it. A treatment with no stop date goes on (the form's "empty
    while it goes on"); one with no start date is left out. A ``day`` that is not a date gives
    []."""
    if not is_date(day):
        return []
    return by_date(e for e in file.active
                   if e.kind == "treatment" and is_date(e.date) and e.date <= day
                   and (e.end_date is None or e.end_date >= day))
