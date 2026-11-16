"""Drug names and drug classes, shared by the workbenches that read treatments (sequencing,
ctDNA, evolution, documents), so each finds a drug in a record's text and names its class one way.

Data is keyed by the cancer's name in lower case, or ``general`` for what holds for every cancer;
a function given a cancer reads ``general`` and that cancer's rows. Names are spelled as the NCI
Thesaurus spells them (CC BY 4.0), lower case. Class names follow the NCI Thesaurus class terms
(Aromatase Inhibitor, Selective Estrogen Receptor Modulator, Selective Estrogen Receptor
Degrader, CDK4/6 Inhibitor, PI3K Inhibitor, PARP Inhibitor, Platinum Compound); the members are
MuFFLe++'s, not rechecked against the Thesaurus here.

``NAMES`` is not exhaustive: it began as MuFFLe++'s breast list (no oxaliplatin, no irinotecan).
A name not found means "not recognised here", never "not named in the record". Finding a name
says the record names that drug, nothing more: nothing here suggests a treatment.
"""

from __future__ import annotations

import re

from tumorkit.model import PatientFile, by_date, is_date

# drug names a record may give; from MuFFLe++ workbench/documents.DRUGS (44 names)
NAMES = {"general": (
    "doxorubicin", "epirubicin", "cyclophosphamide", "paclitaxel", "nab-paclitaxel", "docetaxel",
    "carboplatin", "cisplatin", "capecitabine", "gemcitabine", "eribulin", "vinorelbine",
    "methotrexate", "fluorouracil", "letrozole", "anastrozole", "exemestane", "tamoxifen",
    "fulvestrant", "elacestrant", "camizestrant", "goserelin", "leuprolide", "palbociclib",
    "ribociclib", "abemaciclib", "alpelisib", "inavolisib", "capivasertib", "everolimus",
    "trastuzumab deruxtecan", "trastuzumab emtansine", "trastuzumab", "pertuzumab", "lapatinib",
    "neratinib", "tucatinib", "olaparib", "talazoparib", "pembrolizumab", "atezolizumab",
    "sacituzumab govitecan", "denosumab", "zoledronic acid")}
# class -> its members; from MuFFLe++ evolution.CLASSES, which holds
# workbench/genomics.AROMATASE_INHIBITORS as its "aromatase inhibitor" row
CLASSES = {"general": {
    "aromatase inhibitor": ("letrozole", "anastrozole", "exemestane"),
    "SERM": ("tamoxifen", "toremifene"),
    "SERD": ("fulvestrant", "elacestrant", "camizestrant", "imlunestrant", "giredestrant"),
    "CDK4/6 inhibitor": ("palbociclib", "ribociclib", "abemaciclib"),
    "PI3Kα inhibitor": ("alpelisib", "inavolisib", "taselisib"),
    "PARP inhibitor": ("olaparib", "talazoparib", "niraparib", "rucaparib", "veliparib"),
    "platinum": ("carboplatin", "cisplatin"),
}}
# the classes that count as endocrine therapy, by cancer (read with ENDOCRINE.get(cancer, ()):
# a cancer with no row has none). Breast: MuFFLe++ evolution.ENDOCRINE; the endocrine therapies
# of HR-positive breast cancer in Burstein et al., ASCO guideline update, J Clin Oncol
# 2021;39:3959-3977, doi 10.1200/JCO.21.01392 (PMID 34324367). It leaves out ovarian function
# suppression. Another cancer means something else (prostate: androgen deprivation).
ENDOCRINE = {"breast": ("aromatase inhibitor", "SERM", "SERD")}


def _key(cancer) -> str:
    return cancer.strip().lower() if isinstance(cancer, str) else ""


def _rows(cancer: str) -> tuple[re.Pattern, dict]:
    """The name pattern (longest name first, so "trastuzumab deruxtecan" beats "trastuzumab")
    and the class of each name, for ``general`` and ``cancer``."""
    classes: dict[str, set] = {}
    for key in ("general", cancer):
        for cls, members in CLASSES.get(key, {}).items():
            for name in members:
                classes.setdefault(name, set()).add(cls)
    names = set(classes)
    for key in ("general", cancer):
        names.update(NAMES.get(key, ()))
    alternatives = "|".join(r"\s+".join(map(re.escape, n.split()))
                            for n in sorted(names, key=len, reverse=True))
    return re.compile(rf"\b(?:{alternatives})\b", re.I), classes


def agents(text, cancer: str = "") -> list[str]:
    """The drug names ``text`` contains, lower case, each once, in the order they first appear.
    Anything that is not text gives []."""
    if not isinstance(text, str):
        return []
    pattern, _ = _rows(_key(cancer))
    found = (" ".join(m.group().lower().split()) for m in pattern.finditer(text))
    return list(dict.fromkeys(found))


def classes(text, cancer: str = "") -> set[str]:
    """The classes of the drugs ``text`` names (a drug with no class here adds none)."""
    _, by_name = _rows(_key(cancer))
    return {c for name in agents(text, cancer) for c in by_name.get(name, ())}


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
