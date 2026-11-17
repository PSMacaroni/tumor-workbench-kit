"""Drug names, their aliases, classes and regimen acronyms, shared by the workbenches that read
treatments (treatment lines, sequencing, ctDNA, evolution, documents), so each reads a drug in a
record's text one way. The data is in ``tumorkit.drugs_data``; docs/drugs.md says how to add to it.

What was checked, truthfully: the generic names are base names (no salt), lower case, written
from the builder's knowledge of the NCI Thesaurus and NCI Drug Dictionary spellings (NCI EVS,
CC BY 4.0); a few recent ones were looked up in the NCI Drug Dictionary on 2026-11-16
(obecabtagene autoleucel, datopotamab deruxtecan) and the rest are not rechecked against the
Thesaurus. The regimens checked on cancer.gov's drug-combination pages are listed beside
``drugs_data.REGIMENS``. Class names follow the NCI Thesaurus class terms where it has one; the
members are the builder's reading, not rechecked. Nothing is taken from HemOnc, ATC or RxNorm.

Data is keyed by the cancer's name in lower case, or ``general`` for what holds for every cancer;
a function given a cancer reads ``general`` and that cancer's rows. The list is not exhaustive:
a name not found means "not recognised here", never "not named in the record". Finding a name says
the record names that drug, nothing more: nothing here suggests a treatment or says what a drug
is for or how it is given.

How text is read (``read``): whole words, case-insensitive, longest name first ("trastuzumab
deruxtecan" before "trastuzumab", "nab-paclitaxel" before "paclitaxel"). A hyphen inside a name
stays ("nab-paclitaxel", "ado-trastuzumab emtansine"); a hyphen between two names reads both
("Carboplatin-Paclitaxel"). A biologic's FDA suffix of a hyphen and four letters is read as part of
its name ("fam-trastuzumab deruxtecan-nxki", "bevacizumab-awwb"), unless the four letters are
themselves a name the list holds ("Rituximab-CHOP"). A regimen acronym of three letters or fewer,
or one that is an ordinary word (CHOP, EPOCH), is read only where nothing else in its stretch of
text (between + / , ; : ( ) [ ] or a full stop) is left unread: "AC x4" and "AC-T" are regimens,
"the cap was removed" and "chop the onions" are not. A supportive drug (``drugs_data.SUPPORTIVE``:
leucovorin, corticosteroids, antiemetics, growth factors) named on its own is read apart from
the anticancer agents; a regimen acronym that names one counts it as an agent.
"""

from __future__ import annotations

import re
from functools import cache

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

# where a regimen's stretch of text ends: a separator or a full stop that is not a decimal point
_SEP = re.compile(r"[+/,;:()\[\]]|\.(?![0-9])")
# a word: what lies between spaces, separators, quotes (typographic ones too) and long dashes
_TOKEN = re.compile("[^\\s+/,;:()\\[\\]&\"“”‘’«»–—]+")
_LABEL = re.compile(data.ARM_LABEL)
_SHAPES = tuple((re.compile(p), why) for p, why in data.NOT_DRUG_SHAPES)
_CODE = re.compile(r"[0-9]{1,2}-[a-z]{1,3}")  # a drug code such as 9-ab: kept, not a dose
_SUFFIX = re.compile(r"(.+)-([a-z]{4})")
_REGIMEN_KEYS = {k.lower(): k for k in REGIMENS}
_SUPPORTIVE = frozenset(data.SUPPORTIVE)


def _key(cancer) -> str:
    return cancer.strip().lower() if isinstance(cancer, str) else ""


def _plain(name: str) -> str:
    return " ".join(name.lower().split())


@cache
def _tables(cancer: str) -> tuple[re.Pattern, dict, dict]:
    """The name pattern, the table of every name (name -> (components, kind, guarded, as
    shown)) and the classes of each generic name, for ``general`` and ``cancer``. Built once per
    cancer the data holds a row for."""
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
    biologic = set(data.BIOLOGIC)
    four = "|".join(n for n in table if re.fullmatch("[a-z]{4}", n))
    suffix = rf"(?:-(?!(?:{four})\b)[a-z]{{4}}\b)?"

    def alternative(name: str) -> str:
        words = r"\s+".join(map(re.escape, name.split()))
        return words + (suffix if table[name][0][0] in biologic and len(table[name][0]) == 1
                        else "")
    # grouped by first character (every name starts with a letter or digit), longest first in
    # each group, so a position is tried against one group rather than every name
    groups: dict[str, list] = {}
    for n in sorted(table, key=len, reverse=True):
        groups.setdefault(n[0], []).append(alternative(n)[1:])
    alternatives = "|".join(f"{c}(?:{'|'.join(rest)})" for c, rest in groups.items())
    return re.compile(rf"\b(?:{alternatives})\b", re.I), table, by_name


def _rows(cancer) -> tuple[re.Pattern, dict, dict]:
    key = _key(cancer)
    return _tables(key if key in NAMES or key in CLASSES else "")


def _lookup(name: str, table: dict):
    """The table key of ``name`` (a biologic's four-letter suffix taken off), or None."""
    key = _plain(name)
    if key in table:
        return key
    m = _SUFFIX.fullmatch(key)
    if m and m.group(1) in table and m.group(2) not in table:
        base = table[m.group(1)][0]
        return m.group(1) if len(base) == 1 and base[0] in data.BIOLOGIC else None
    return None


def _not_drug(word: str) -> bool:
    if word in data.NOT_DRUG_WORDS or not any(ch.isalnum() for ch in word):
        return True
    if _CODE.fullmatch(word) and word.split("-")[1] not in data.NOT_DRUG_WORDS:
        return False  # a drug code the list does not hold (10-mg is a dose, not a code)
    return any(shape.fullmatch(word) for shape, _ in _SHAPES)


def _runs(text: str, start: int, end: int, found: list) -> list[list[str]]:
    """The words of text[start:end] outside the names ``found`` that are not read, as runs of
    neighbours: a name, a separator or a word that is read ends a run."""
    runs, run, at = [], [], start

    def close():
        nonlocal run
        if run:
            runs.append(run)
        run = []
    for s, e in [(s, e) for s, e, _ in found] + [(end, end)]:
        words = [w for w in (w.strip("-.'*") for w in _TOKEN.findall(text, at, s)) if w]
        k = 0
        while k < len(words):
            word = words[k].lower()
            after = words[k + 1].lower() if k + 1 < len(words) else ""
            if ((word in data.BEFORE_A_NUMBER and after[:1].isdigit())
                    or (word == "arm" and _LABEL.fullmatch(after))):
                close()
                k += 2  # x 6, q 3, D 1, Arm A, Arm 2b
                continue
            if _not_drug(word):
                close()
            else:
                run.append(words[k])
            k += 1
        close()
        at = e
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


def read(text, cancer: str = "") -> dict:
    """What ``text`` names, as a dict:

    - ``agents``: the anticancer agents' generic names, each once, in the order they first
      appear; an alias reads as its generic name, a regimen acronym as its components in its own
      order (a supportive drug a regimen names, such as FOLFOX's leucovorin, included);
    - ``supportive``: the supportive drugs named on their own (a premedication), apart;
    - ``regimens``: the acronyms found, as usually written;
    - ``aliases``: each alias found, lower case, with the generic name it was read as;
    - ``rest``: the words not read as a drug, a regimen, a dose, a unit, or a schedule, route,
      form, joining, course or trial word, as a list of parts as written, one per run of
      neighbouring words ("Drugx followed by Drugy" gives two); [] when everything was read.

    Anything that is not text reads as nothing."""
    out = {"agents": [], "supportive": [], "regimens": [], "aliases": {}, "rest": []}
    if not isinstance(text, str):
        return out
    text = text.replace("²", "2")
    pattern, table, _ = _rows(cancer)
    found = [(m.start(), m.end(), k) for m in pattern.finditer(text)
             if (k := _lookup(m.group(), table))]
    kept, i = [], 0
    for start, end in _pieces(text, found):
        inside = []
        while i < len(found) and found[i][0] < end:
            inside.append(found[i])
            i += 1
        runs = _runs(text, start, end, inside)
        # a guarded acronym is read only where no word of two letters or more is left unread
        if any(len(w) > 1 for r in runs for w in r) and any(table[k][2] for _, _, k in inside):
            inside = [f for f in inside if not table[f[2]][2]]
            runs = _runs(text, start, end, inside)
        kept += inside
        out["rest"] += [" ".join(r) for r in runs]
    agents, supportive, regimens = [], [], []
    for _, _, k in kept:
        parts, kind, _, shown = table[k]
        if kind == "regimen":
            agents += parts
            regimens.append(shown)
            continue
        (supportive if parts[0] in _SUPPORTIVE else agents).append(parts[0])
        if kind == "alias":
            out["aliases"][k] = parts[0]
    out["agents"] = list(dict.fromkeys(agents))
    out["supportive"] = [d for d in dict.fromkeys(supportive) if d not in out["agents"]]
    out["regimens"] = list(dict.fromkeys(regimens))
    return out


def agents(text, cancer: str = "") -> list[str]:
    """The drug names ``text`` contains, lower case, each once, in the order they first appear;
    an alias reads as its generic name and a regimen as its components. A supportive drug named on
    its own is not one of them (see ``read``). Anything that is not text gives []."""
    return read(text, cancer)["agents"]


def classes(text, cancer: str = "") -> set[str]:
    """The classes of the drugs ``text`` names (a drug with no class here adds none)."""
    by_name = _rows(cancer)[2]
    return {c for name in agents(text, cancer) for c in by_name.get(name, ())}


def known(name) -> bool:
    """Whether ``name`` is a generic name or an alias the list holds (a regimen is not a drug
    name: see ``regimen``)."""
    table = _rows("")[1]
    key = _lookup(name, table) if isinstance(name, str) else None
    return key is not None and table[key][1] != "regimen"


def alias_of(name) -> str | None:
    """The generic name an alias stands for; None for a generic name or a name not held."""
    table = _rows("")[1]
    key = _lookup(name, table) if isinstance(name, str) else None
    return ALIASES.get(key) if key else None


def regimen(acronym) -> tuple | None:
    """The components of a regimen acronym, in its own order, or None."""
    key = _REGIMEN_KEYS.get(_plain(acronym)) if isinstance(acronym, str) else None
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
