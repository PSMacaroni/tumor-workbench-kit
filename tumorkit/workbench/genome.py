"""The genome views of the sequencing workbench, for any cancer: copy-number calls and the
landscape, two ploidy estimates side by side, mutational burden, allele fractions with their
interval and the clonal range, one copy-number result per gene across the file's tests
(``cn_results``, the one rule every view reads), the pathway map, the evidence entries a variant
has, and a plain word search over them.

Every function takes what a file holds, reads ``details`` with ``.get`` and type checks, and
never raises on a hand-edited entry. Adapted from MuFFLe++ ``workbench/genome.py`` (MIT):
``cn_call``, ``ploidy_check``, ``landscape``, ``burden``, ``allele_fractions``, ``pathway_map``,
``pathway_summary`` and ``search``, generalized from one TCGA bundle to the kit's entries.
"""

from __future__ import annotations

import math
import re
import statistics
from functools import lru_cache

from tumorkit import dna, genesets
from tumorkit.intake.copy_number import chrom as norm_chrom
from tumorkit.model import (
    HYPOTHESIS,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    PatientFile,
    Source,
    count,
    finite,
    show_date,
    whole,
)
from tumorkit.workbench.sequencing_data import PATHWAY_SAYS

CALLS = {-2: "deep deletion", -1: "loss", 0: "neutral", 1: "gain", 2: "amplification"}
ALTERED = (-2, -1, 1, 2)
DEEP_DELETION = Source(LITERATURE, "deep deletion = no copy of the gene left (0 copies): "
                                   "Van Loo et al. PNAS 2010;107:16910-16915, "
                                   "doi 10.1073/pnas.1009843107")
LOSS_GAIN = Source(PLACEHOLDER, "loss = fewer copies than the ploidy, gain = more but fewer than "
                                "twice it; MuFFLe++'s rule, not calibrated")
AMPLIFICATION = Source(PLACEHOLDER, "amplification = at least twice the ploidy, by analogy with "
                                    "the ASCO/CAP HER2 in situ hybridization ratio of 2.0 (a "
                                    "breast guideline); not validated on copy-number calls")
LEVELS = Source(LITERATURE, "five levels in the format of GISTIC's thresholded calls: Mermel et "
                            "al. Genome Biol 2011;12:R41, doi 10.1186/gb-2011-12-4-r41; the "
                            "cutoffs are the kit's, not GISTIC's")
MEDIAN_GENES, MEDIAN_CHROMS = 500, 10
MEDIAN_SOURCE = Source(PLACEHOLDER, "ploidy by the median rule: the median gene-level copy number, "
                                    f"rounded, from a table of at least {MEDIAN_GENES} genes on at "
                                    f"least {MEDIAN_CHROMS} chromosomes (MuFFLe++'s rule; the "
                                    "sizes are the kit's, not calibrated)")
PLOIDY_RATIO = 1.5
PLOIDY_SOURCE = Source(PLACEHOLDER, f"two ploidy estimates disagree when one is {PLOIDY_RATIO:g} "
                                    "times the other or more; not calibrated")
EXOME_MB = 38.0
EXOME_SOURCE = Source(LITERATURE, "38 Mb as the size of the exome: Chalmers et al. Genome Med "
                                  "2017;9:34, doi 10.1186/s13073-017-0424-2 (TCGA exomes)")
KEYNOTE_RATE = 10.0
KEYNOTE_SOURCE = Source(LITERATURE, "10 mutations per Mb on FoundationOne CDx in ten non-breast "
                                    "cohorts: Marabelle et al. Lancet Oncol 2020;21:1353-1365, "
                                    "doi 10.1016/S1470-2045(20)30445-9; that assay counts "
                                    "synonymous calls too; shown, never applied")
POISSON = Source(LITERATURE, "95% Poisson interval for a count: exact up to 2,000 (Garwood F, "
                             "Biometrika 1936;28:437-442), above it Byar's approximation "
                             "(Breslow NE, Day NE. Statistical Methods in Cancer Research, vol. "
                             "II. IARC Scientific Publications 82, 1987)")
PATHWAY_NOTE = ("A grouping of genes by pathway from the sources listed; arrows of signaling are "
                "not drawn. Hypothesis: a hit on a pathway is not proof the pathway is active in "
                "this tumor.")
AM_LIMITS = ("AlphaMissense has not been validated for, and is not approved for, any clinical "
             "use (its authors); it predicts pathogenicity, not somatic oncogenicity.")
NO_GENE_COPIES = ("segments give no copies at a gene, so the clonal range cannot be assessed from "
                  "them (copies are never derived from a log2 ratio here)")
CN_WORDS = {"amplified": {2}, "amplification": {2}, "deleted": {-2}, "deep deletion": {-2},
            "deletion": {-2}, "loss": {-1, -2}, "lost": {-1, -2}, "gain": {1, 2},
            "gained": {1, 2}}


def _d(entry) -> dict:
    d = getattr(entry, "details", None)
    return d if isinstance(d, dict) else {}


def sample_name(entry) -> str:
    """The sample a sequencing entry names, else the entry's name."""
    s = _d(entry).get("sample")
    return s if isinstance(s, str) and s.strip() else str(getattr(entry, "name", ""))


def _list(d: dict, key: str) -> list:
    value = d.get(key)
    return [x for x in value if isinstance(x, dict)] if isinstance(value, (list, tuple)) else []


def good_variants(entry) -> list[dict]:
    """An entry's variants that have a text gene and change (a hand-edited one may not)."""
    return [v for v in _list(_d(entry), "variants")
            if isinstance(v.get("gene"), str) and isinstance(v.get("change"), str)]


def _fraction(x) -> float | None:
    return x if finite(x) and 0 < x <= 1 else None


# --------------------------------------------------------------------------- copy number

def _half_up(x) -> int:
    """``x`` rounded with halves up (2.5 -> 3), not Python's halves to even."""
    return math.floor(x + 0.5)


def cn_call(copies, ploidy) -> int | None:
    """The copy-number call of one gene: -2 deep deletion (0 copies; with a ploidy, copies that
    round to 0), else against the ploidy, both rounded half up (ploidy at least 1): -1 loss, 0
    neutral, 1 gain, 2 amplification (at least twice the ploidy). None when the copies are
    unusable, or when they are above 0 and the ploidy is unusable."""
    if not (finite(copies) and copies >= 0):
        return None
    if copies == 0:
        return -2
    if not (finite(ploidy) and ploidy > 0):
        return None
    c, p = _half_up(copies), max(1, _half_up(ploidy))
    if c == 0:
        return -2
    if c < p:
        return -1
    if c == p:
        return 0
    return 1 if c < 2 * p else 2


def _copies(g: dict):
    c = g.get("copies")
    return c if finite(c) and c >= 0 else None


def _file_call(g: dict):
    c = g.get("call")
    return c if isinstance(c, int) and not isinstance(c, bool) and -2 <= c <= 2 else None


def median_ploidy(entry) -> int | None:
    """MuFFLe++'s median rule: the median gene-level copy number, rounded, at least 1; only from
    a table of at least ``MEDIAN_GENES`` genes on ``MEDIAN_CHROMS`` chromosomes (a few focal
    genes would drive it), else None."""
    rows = [g for g in _list(_d(entry), "copy_number") if _copies(g) is not None]
    chroms = {norm_chrom(g["chrom"]) for g in rows if isinstance(g.get("chrom"), str)} - {""}
    if len(rows) < MEDIAN_GENES or len(chroms) < MEDIAN_CHROMS:
        return None
    return max(1, _half_up(statistics.median(_copies(g) for g in rows)))


def ploidy_of(entry) -> tuple:
    """(ploidy, where it comes from): the entry's stated ploidy, else the median rule, else
    (None, "not stated")."""
    stated = _d(entry).get("ploidy")
    if finite(stated) and 0 < stated <= 10:
        src = _d(entry).get("estimates_source")
        return stated, "stated" + (f" ({src[:40]})" if isinstance(src, str) and src else "")
    med = median_ploidy(entry)
    return (med, "median rule") if med is not None else (None, "not stated")


def ploidy_check(entry) -> dict | None:
    """The median rule's ploidy against the ploidy the entry states; None without both. When one
    is ``PLOIDY_RATIO`` times the other or more, every call by the rule is in doubt."""
    stated, med = _d(entry).get("ploidy"), median_ploidy(entry)
    if med is None or not (finite(stated) and 0 < stated <= 10):
        return None
    ratio = max(med, stated) / min(med, stated)
    off = ratio >= PLOIDY_RATIO
    return {"median": med, "stated": stated, "ratio": round(ratio, 2), "disagree": off,
            "source": PLOIDY_SOURCE, "evidence": INFERENCE,
            "text": f"ploidy {med:g} by the median rule against {stated:g} as stated"
                    + (f" ({ratio:.1f}-fold): calls relative to the median rule are in doubt"
                       if off else "")}


def chrom_rank(c) -> tuple:
    """The sort key of a chromosome: 1 to 22, X, Y, MT, then anything else."""
    c = norm_chrom(c) if isinstance(c, str) else ""
    if c.isascii() and c.isdecimal():
        return (int(c), "")
    return ({"X": 23, "Y": 24, "MT": 25}.get(c, 26 if c else 99), c)


def landscape(entry) -> list[dict]:
    """One row per gene of the entry's ``copy_number`` in genome order (genes with no position
    last, in file order): copies, and the call the file states (observed: it wins) or the rule's
    call from copies and ploidy. A rule's call is a model inference (copies against an
    estimated ploidy under placeholder cutoffs), except 0 copies, which is observed."""
    ploidy, pfrom = ploidy_of(entry)
    rows = []
    for i, g in enumerate(_list(_d(entry), "copy_number")):
        if not isinstance(g.get("gene"), str) or not g["gene"].strip():
            continue
        copies, stated = _copies(g), _file_call(g)
        rule = cn_call(copies, ploidy)
        call = stated if stated is not None else rule
        start = g.get("start") if whole(g.get("start")) else None
        chrom = norm_chrom(g["chrom"]) if isinstance(g.get("chrom"), str) else ""
        source = "file" if stated is not None else "rule" if rule is not None else ""
        observed = source == "file" or copies == 0
        rows.append({
            "gene": g["gene"], "chrom": chrom, "start": start, "copies": copies,
            "ploidy": ploidy, "ploidy_from": pfrom, "call": call,
            "call_text": CALLS.get(call, "not called"), "call_from": source, "rule_call": rule,
            "log2": (round(math.log2(max(copies, 0.25) / ploidy), 3)
                     if copies is not None and ploidy else None),
            "evidence": OBSERVED if observed or source == "" else INFERENCE,
            "_order": (chrom_rank(chrom), start is None, start or 0, i)})
    rows.sort(key=lambda r: r.pop("_order"))
    return rows


def how(row: dict) -> str:
    """Where a landscape row's call comes from, in words, with the unrounded copies."""
    copies = "" if row["copies"] is None else f"{_n_copies(row['copies'])}, "
    if row["call_from"] == "file":
        return f"{copies}as the file calls it"
    if row["call_from"] == "rule":
        if row["copies"] == 0:
            return "0 copies (definition)"
        cut = "placeholder cutoffs" if row["call"] != -2 else "rounded to 0 copies"
        return (f"{copies}by the rule against ploidy {row['ploidy']:g} ({row['ploidy_from']}), "
                f"{cut}")
    return f"{copies}no call: ploidy not stated" if copies else "no call"


def threshold(row: dict) -> Source | None:
    """The source of a landscape row's call: None for the file's own call or for no call."""
    if row.get("call_from") != "rule":
        return None
    return {-2: DEEP_DELETION, 2: AMPLIFICATION}.get(row.get("call"), LOSS_GAIN)


def segments(entry) -> list[dict]:
    """The entry's well-formed segments in genome order: chrom, start, end (1-based, both
    inside), log2, copies."""
    out = []
    for s in _list(_d(entry), "segments"):
        if not (isinstance(s.get("chrom"), str) and whole(s.get("start"))
                and whole(s.get("end")) and 1 <= s["start"] <= s["end"]):
            continue
        lg, cp = s.get("log2"), s.get("copies")
        out.append({"chrom": norm_chrom(s["chrom"]), "start": s["start"], "end": s["end"],
                    "log2": lg if finite(lg) else None,
                    "copies": cp if finite(cp) and cp >= 0 else None})
    return sorted(out, key=lambda s: (chrom_rank(s["chrom"]), s["start"]))


# --------------------------------------------------------------------------- burden

def _poisson_cdf(k: int, mu: float) -> float:
    """P(X <= k) for a Poisson count of mean ``mu``, summed in log space."""
    if mu <= 0:
        return 1.0
    total, log_mu = 0.0, math.log(mu)
    for i in range(k + 1):
        total += math.exp(i * log_mu - mu - math.lgamma(i + 1))
    return min(1.0, total)


COUNTED = {True: "calls that passed the file's filter",
           False: "every record in the file; it has no filter column",
           None: "calls counted as passed; the file does not record whether it was filtered"}
EXACT_UP_TO = 2_000  # the exact sums are quick up to here; Byar's approximation above it
Z95 = 1.959964


def byar_interval(k: int) -> tuple[float, float]:
    """Byar's approximation of the 95% Poisson interval for a count ``k`` of at least 1."""
    lower = k * (1 - 1 / (9 * k) - Z95 / (3 * math.sqrt(k))) ** 3
    upper = (k + 1) * (1 - 1 / (9 * (k + 1)) + Z95 / (3 * math.sqrt(k + 1))) ** 3
    return lower, upper


def interval_method(k) -> str:
    """The method behind ``poisson_interval(k)``, in words."""
    return ("exact Poisson 95% interval (Garwood 1936)" if whole(k) and k <= EXACT_UP_TO else
            "Byar's approximation of the 95% Poisson interval (Breslow and Day 1987)")


@lru_cache(maxsize=4096)  # a count is a small int; a page asks for the same ones often
def poisson_interval(k: int, alpha: float = 0.05) -> tuple[float, float] | None:
    """The 95% interval of a Poisson mean from a count ``k``: exact (Garwood) by bisection up to
    ``EXACT_UP_TO``, Byar's approximation above it; None for a count that is not a whole
    number."""
    if not whole(k):
        return None
    if k > EXACT_UP_TO:
        return byar_interval(k)

    def solve(target, below):  # the mean where P(X <= below) equals target
        lo, hi = 0.0, k + 10 * math.sqrt(k + 1) + 20
        for _ in range(80):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if _poisson_cdf(below, mid) > target else (lo, mid)
        return (lo + hi) / 2

    low = 0.0 if k == 0 else solve(1 - alpha / 2, k - 1)
    return low, solve(alpha / 2, k)


def _territory(d: dict) -> tuple:
    """(megabases, source): the territory the entry states (no source: the import's own
    statement), else 38 Mb when the assay names an exome, else (None, None)."""
    mb = d.get("territory_mb")
    if finite(mb) and mb > 0:
        return mb, None
    assay = d.get("assay") if isinstance(d.get("assay"), str) else ""
    if re.search(r"\bexome\b|\bWES\b", assay, re.I):
        return EXOME_MB, EXOME_SOURCE
    return None, None


def burden(entry) -> dict:
    """The mutation burden of one sequencing entry: the protein-altering calls that passed the
    file's filter, counted before any panel filter (observed), and, with a territory (the
    entry's ``territory_mb``, else 38 Mb for an exome), the rate per Mb with its exact Poisson
    interval (a model inference). A published cutoff uses its own assay's definition: shown,
    never applied."""
    d = _d(entry)
    c = d.get("counts")
    base = {"measured": False, "entry_id": getattr(entry, "id", ""), "sample": sample_name(entry)}
    if not (isinstance(c, dict) and all(whole(c.get(k)) for k in
                                        ("records", "passed", "protein_altering"))):
        return base | {"note": "the file does not state how many calls it held: no burden"}
    mb, src = _territory(d)
    k = c["protein_altering"]
    rate = k / mb if mb else None
    iv = poisson_interval(k) if mb else None
    # True: the file's filter was read; False: it has none (a MAF with no FILTER column); None:
    # an older entry that does not record which
    filtered = c.get("filtered") if isinstance(c.get("filtered"), bool) else None
    text = (f"{k} protein-altering calls passed the file's filter (of {c['passed']} passed, "
            f"{c['records']} records)" if filtered else
            f"{k} protein-altering calls, every record in the file (it has no filter column; "
            f"{c['records']} records)" if filtered is False else
            f"{k} protein-altering calls of {c['passed']} counted as passed, {c['records']} "
            "records (the file does not record whether it was filtered)")
    if rate is not None:
        text += (f": {rate:.2f} per megabase of the stated territory ({mb:g} Mb"
                 + (", the exome estimate" if src is not None else "") + ")"
                 + (f", 95% interval {iv[0] / mb:.2f} to {iv[1] / mb:.2f}, "
                    f"{interval_method(k)}" if iv else ""))
    else:
        text += "; no rate: the assay's territory is not stated"
    return base | {
        "measured": True, "records": c["records"], "passed": c["passed"],
        "protein_altering": k, "territory_mb": mb, "territory_source": src, "rate": rate,
        "low": iv[0] / mb if iv else None, "high": iv[1] / mb if iv else None,
        "interval_source": POISSON, "interval_method": interval_method(k),
        "filtered": filtered, "counted": COUNTED[filtered],
        "reference": {"rate": KEYNOTE_RATE, "source": KEYNOTE_SOURCE},
        "evidence": {"count": OBSERVED, "rate": INFERENCE}, "text": text,
        "uncertainty": "the rate depends on the caller's filters and the territory; a published "
                       "cutoff uses its own assay's definition and is not applied here"}


# --------------------------------------------------------------------------- allele fractions

def cn_match(file: PatientFile, entry) -> dict:
    """The copy number and purity a variant entry is read with: its own, else those of the one
    copy-number entry of the same sample name and date. ``{"copies", "purity", "from",
    "note"}``; when no single entry matches, empty copies and a note that says why."""
    own = {r["gene"]: r["copies"] for r in landscape(entry) if r["copies"] is not None}
    purity = _fraction(_d(entry).get("purity"))
    out = {"copies": own, "purity": purity, "purity_from": "this entry" if purity else "",
           "from": getattr(entry, "id", "") if own else "", "note": ""}
    if own and purity:
        return out
    name, day = sample_name(entry), getattr(entry, "date", None)
    same = [e for e in dna.samples(file) if e is not entry and e.id != getattr(entry, "id", None)
            and dna.is_copy_number(e) and sample_name(e) == name and e.date == day]
    if len(same) != 1:
        out["note"] = ("no copy-number test of this sample on this date" if not same else
                       f"{len(same)} copy-number tests of this sample on {day or 'no date'}; "
                       f"none is picked ({', '.join(e.id for e in same)})")
        return out
    cn = same[0]
    if not own:
        out["copies"] = {r["gene"]: r["copies"] for r in landscape(cn) if r["copies"] is not None}
        out["from"] = cn.id
        if not out["copies"] and segments(cn):
            out["note"] = NO_GENE_COPIES
    if not purity and _fraction(_d(cn).get("purity")):
        src = _d(cn).get("estimates_source")
        out["purity"] = _d(cn)["purity"]
        out["purity_from"] = f"copy-number entry {cn.id}" + (
            f" ({src[:40]})" if isinstance(src, str) and src else "")
    return out


def _ccf(vaf, purity, copies):
    return (dna.ccf(vaf, purity, copies) if vaf is not None and purity and copies is not None
            and copies >= 1 else None)


def allele_fractions(file: PatientFile, entry) -> list[dict]:
    """Each variant of one sequencing entry: read counts and allele fraction (observed), its 95%
    Wilson interval, the purity, the gene's copies, the clonal range and how the fraction sits in
    it, and the cancer cell fraction at the fraction and at the interval's bounds (model
    inferences: they assume the gene's copy number holds at the variant, one mutant copy and
    diploid normal cells)."""
    plasma = dna.sample_type(entry) == "plasma"
    m = cn_match(file, entry)
    purity, cn = m["purity"], m["copies"]
    out = []
    for v in good_variants(entry):
        alt, depth = v.get("alt"), v.get("depth")
        reads = whole(alt) and whole(depth) and alt <= depth and depth > 0
        vaf = alt / depth if reads else (v["vaf"] if finite(v.get("vaf"))
                                         and 0 <= v["vaf"] <= 1 else None)
        iv = dna.wilson(alt, depth) if reads else None
        copies = cn.get(v["gene"])
        rng = None if plasma else dna.clonal_range(purity, copies)
        missing = [w for w, gone in (("purity not stated", purity is None),
                                     ("copies at the gene not stated", copies is None),
                                     ("read counts not stated", iv is None)) if gone]
        if plasma:
            fit = "not assessed: a plasma sample (cell-free DNA, not a share of tumor cells)"
        elif missing:
            fit = "not assessed: " + ", ".join(missing)
        elif rng is None:
            fit = "not assessed: fewer than 1 copy at the gene"
        elif iv[1] < rng[0]:
            fit = "below the clonal range: possibly subclonal, or less tumor at this spot"
        elif iv[0] > rng[1]:
            fit = "above the clonal range: the purity or copy-number estimate may be off here"
        else:
            fit = "within the clonal range"
        cell = lo = hi = None
        if not plasma and iv is not None:
            cell, lo, hi = _ccf(vaf, purity, copies), _ccf(iv[0], purity, copies), \
                _ccf(iv[1], purity, copies)
        why = ("" if cell is not None else "a plasma sample" if plasma else
               "no read counts" if iv is None else ", ".join(missing) or
               "fewer than 1 copy at the gene")
        out.append({"gene": v["gene"], "change": v["change"], "alt": alt if reads else None,
                    "depth": depth if reads else None, "vaf": vaf,
                    "lo": iv[0] if iv else None, "hi": iv[1] if iv else None,
                    "purity": purity, "purity_from": m["purity_from"], "copies": copies,
                    "copies_from": m["from"], "note": m["note"], "clonal_range": rng,
                    "fit": fit, "ccf": cell, "ccf_low": lo, "ccf_high": hi, "ccf_why": why,
                    "evidence": {"reads": OBSERVED, "interval": INFERENCE, "fit": INFERENCE},
                    "assumptions": "Wilson 95% interval; ABSOLUTE relation (Carter et al. 2012):"
                                   " the gene's copy number at the variant, normal cells "
                                   "diploid, one mutant copy for the cell fraction"})
    return out


# --------------------------------------------------------------------------- one result per gene

def cn_results(file: PatientFile) -> dict[str, dict]:
    """gene -> its copy number across the file's active tests. This is the one rule that the
    findings, the alerts, the pathway map and the search all read, so a call an active test
    holds is in every one of them or in none.

    1. A row with no call is not a result. A test that measured the gene without a call never
       replaces a called result: it is named beside it (``uncalled``).
    2. The latest dated test that calls the gene gives its result. An undated test is used only
       for a gene no dated test calls (``undated``).
    3. Two or more tests that call the gene on that date (``stand``) are a tie. Equal calls:
       that call is the result (``call``) and every test is named. Different calls: none is
       picked (``differ``, ``call`` None) and each test's call is given.

    Every other test that calls the gene is kept beside the result: ``earlier`` (on an earlier
    date, latest first) and ``unused`` (undated, while a dated test calls the gene).
    ``changes`` holds every call other than neutral that any test of the gene makes."""
    carried: dict[str, list] = {}
    for e in dna.samples(file):
        test = {"entry_id": e.id, "date": e.date or None, "sample": sample_name(e),
                "shown": show_date(file, e.date or None)}
        for r in landscape(e):  # rows made for this call: each takes its test's id and date
            r.update(test)
            carried.setdefault(r["gene"], []).append(r)
    out = {}
    for gene, tests in carried.items():
        called = [t for t in tests if t["call"] is not None]
        dated = [t for t in called if t["date"]]
        last = max((t["date"] for t in dated), default=None)
        stand = [t for t in called if t["date"] == last]
        calls = sorted({t["call"] for t in stand})
        call = calls[0] if len(calls) == 1 else None
        copies = {t["copies"] for t in stand}
        out[gene] = {
            "gene": gene, "tests": tests, "stand": stand, "date": last,
            "undated": bool(stand) and last is None, "differ": len(calls) > 1, "call": call,
            "call_text": CALLS.get(call, "the tests differ" if stand else "not called"),
            "copies": copies.pop() if len(copies) == 1 else None,
            "entry_ids": list(dict.fromkeys(t["entry_id"] for t in stand)),
            "earlier": [t for t in reversed(dated) if t["date"] != last],
            "unused": [t for t in called if not t["date"]] if last else [],
            "uncalled": [t for t in tests if t["call"] is None],
            "changes": sorted({t["call"] for t in called} & set(ALTERED))}
    return out


def _n_copies(c) -> str:
    return f"{c:g} {'copy' if c == 1 else 'copies'}"


def _who(t: dict, sampled: bool) -> str:
    """A test by its entry id, with its sample when the gene's tests come from more than one."""
    return t["entry_id"] + (f" of sample {t['sample'][:40]}" if sampled else "")


def _test(t: dict, sampled: bool, dated: bool = True) -> str:
    """One test's reading of a gene: "e0003 amplification (9 copies) on 2026-03-01"."""
    return (_who(t, sampled) + (f" {t['call_text']}" if t["call"] is not None else "")
            + ("" if t["copies"] is None else f" ({_n_copies(t['copies'])})")
            + ("" if not dated else f" on {t['shown']}" if t["date"] else ", undated"))


def by_rule(tests) -> bool:
    """True when the kit's rule made one of these calls from copies above 0 and a ploidy: a
    model inference under placeholder cutoffs (0 copies is a deep deletion by definition)."""
    return any(t["call_from"] == "rule" and t["copies"] != 0 for t in tests)


def _agreed(stand) -> str:
    """What tied tests that agree share: their copies ("8 to 9 copies" when they differ) and
    whether the rule made a call."""
    copies = sorted({t["copies"] for t in stand if t["copies"] is not None})
    words = ([f"{copies[0]:g} to {copies[-1]:g} copies"] if len(copies) > 1 else
             [_n_copies(copies[0])] if copies else [])
    if by_rule(stand):
        words.append("by the rule, placeholder cutoffs")
    return f" ({', '.join(words)})" if words else ""


def cn_text(rec: dict, short: bool = False) -> str:
    """One gene's copy number in words (a ``cn_results`` value), with every test that carries
    the gene named. First the result: one test's call with how it was made and its sample; a
    call that tied tests share, with their ids; or each tied test's call when they differ.
    Then the tests beside it: earlier calls, undated calls that were not used, and tests that
    measured the gene without a call. ``short`` keeps the result to its call."""
    stand = rec["stand"]
    sampled = len({t["sample"] for t in rec["tests"]}) > 1
    parts = []
    if rec["differ"]:
        tests = ", ".join(_test(t, sampled, False) for t in stand)
        parts.append(tests if short else tests + (
            f" on {stand[0]['shown']}" if rec["date"] else ", undated")
            + "; the tests differ and none is picked")
    elif len(rec["entry_ids"]) > 1:
        tests = (f"{len(stand)} tests on {stand[0]['shown']}" if rec["date"]
                 else f"{len(stand)} undated tests")
        ids = ", ".join(_who(t, sampled) for t in stand)
        parts.append(f"{rec['call_text']}{_agreed(stand)}, the same in {tests} ({ids})")
    elif stand:
        t = stand[0]
        said = rec["call_text"] if short else (f"{rec['call_text']} ({how(t)}) in sample "
                                               f"{t['sample'][:40]}")
        parts.append(said + (", from an undated test" if rec["undated"] else
                             f" on {t['shown']}" if len(rec["tests"]) > 1 and not short else ""))
    for label, tests, dated in (("earlier", rec["earlier"], True),
                                ("undated, not used", rec["unused"], False),
                                ("measured, not called", rec["uncalled"], True)):
        if tests:
            parts.append(f"{label}: " + ", ".join(_test(t, sampled, dated) for t in tests))
    return "; ".join(parts)


# --------------------------------------------------------------------------- pathways

def pathway_map(file: PatientFile) -> list[dict]:
    """Per pathway of the file's cancer (``tumorkit.genesets.PATHWAYS``; none for a cancer with
    no row): each gene's mutation status ("mutated", "not found" where a panel listed it, else
    "not measured") and its copy number in words (``cn_text``: every test that carries the gene,
    else "not measured"), kept apart, with the sources and what each reports. A null panel lists
    no gene: any gene may have been tested, so a gene it did not report stays not measured.

    A gene is ``open`` when its copy number is not one result to read alone: its tied tests
    differ, no test calls it, or its result is neutral beside a test that calls a change or
    measured it without a call. Such a gene is never "not altered": its status says every test.
    A hypothesis: the grouping is the papers'."""
    sets = genesets.PATHWAYS.get(file.cancer, {})
    if not isinstance(sets, dict) or not sets:
        return []
    tests = [e for e in dna.samples(file) if not dna.is_copy_number(e)]
    hits: dict[str, list[str]] = {}
    for e in tests:
        for v in good_variants(e):
            names = hits.setdefault(v["gene"], [])
            if f"{v['gene']} {v['change']}" not in names:
                names.append(f"{v['gene']} {v['change']}")
    panels = {g for e in tests if isinstance(_d(e).get("panel"), (list, tuple))
              for g in _d(e)["panel"] if isinstance(g, str)}
    results = cn_results(file)
    says = dict(PATHWAY_SAYS.get(file.cancer, {}))
    out = []
    for name, pw in sets.items():
        nodes = []
        for g in pw.get("genes", ()):
            r = results.get(g)
            mutation = ("mutated" if g in hits else "not found" if g in panels
                        else "not measured")
            open_ = r is not None and (r["differ"] or not r["stand"] or (
                r["call"] == 0 and bool(r["changes"] or r["uncalled"])))
            marks = (["mutated"] if g in hits else []) + (
                [cn_text(r, short=True)] if r is not None and r["call"] in ALTERED else [])
            copy = cn_text(r) if r is not None else "not measured"
            if open_:
                status = ("mutated; " if g in hits else "") + copy + (
                    "" if g in hits else "; not mutated" if mutation == "not found"
                    else "; mutations not measured")
            elif marks:
                status = "; ".join(marks)
            elif r is not None:  # one neutral result and nothing beside it
                status = ("not altered" if mutation != "not measured" else
                          "no copy-number change; mutations not measured")
            else:
                status = ("not mutated; copy number not measured" if mutation == "not found"
                          else "not measured")
            nodes.append({"gene": g, "status": status, "statuses": marks, "mutation": mutation,
                          "copy_number": copy, "open": open_, "variants": hits.get(g, [])})
        said = dict(says.get(name, ()))
        out.append({
            "pathway": name, "genes": nodes, "evidence": HYPOTHESIS,
            "altered": [f"{n['gene']} ({', '.join(n['statuses'])})" for n in nodes
                        if n["statuses"]],
            "unknown": [n["gene"] for n in nodes if n["status"] == "not measured"],
            "open": [n["gene"] for n in nodes if n["open"]],
            "sources": [genesets.reference(k) | {"says": said.get(k, "")}
                        for k in pw.get("sources", ()) if genesets.reference(k)]})
    return out


# --------------------------------------------------------------------------- evidence entries

def civic_entries(file: PatientFile) -> list[dict]:
    """The active CIViC evidence entries of the file's cancer (or with no cancer named), as
    their details plus the entry id."""
    out = []
    for e in file.active:
        d = _d(e)
        about = d.get("about") if isinstance(d.get("about"), dict) else {}
        cancer = about.get("cancer", "")
        if (e.kind == "evidence" and d.get("source") == "civic" and isinstance(cancer, str)
                and cancer.strip().lower() in ("", file.cancer)
                and isinstance(about.get("gene"), str)):
            out.append({**d, "about": about, "entry_id": e.id})
    return out


def civic_items(file: PatientFile, gene: str, change: str | None = None) -> list[dict]:
    """CIViC items about ``gene``: with ``change``, those asked for this change or for the gene
    as a whole (``about.change`` empty); without it, every item of the gene."""
    out = []
    for i in civic_entries(file):
        if i["about"].get("gene") != gene:
            continue
        asked = i["about"].get("change", "")
        if change is None or asked in ("", change):
            out.append(i)
    return sorted(out, key=lambda i: ("ABCDE".find(str(i.get("level") or "?")) % 6,
                                      str(i.get("ref", ""))))


def vep_item(file: PatientFile, gene: str, change: str) -> dict | None:
    """The latest active Ensembl VEP entry for this variant, matched by its HGVS name."""
    from tumorkit.evidence import hgvs  # another part's package: imported when needed
    name = hgvs(gene, change) if isinstance(gene, str) and isinstance(change, str) else None
    found = None
    for e in file.active:
        d = _d(e)
        if (name and e.kind == "evidence" and d.get("source") == "vep"
                and d.get("ref") == name):
            found = {**d, "entry_id": e.id}
    return found


def vep_lines(item: dict) -> list[str]:
    """One line for the consequence, one per score VEP returned (type-checked)."""
    cons = item.get("consequence") if isinstance(item.get("consequence"), str) else "?"
    impact = item.get("impact") if isinstance(item.get("impact"), str) else ""
    lines = [f"consequence: {cons[:40].replace('_', ' ')}"
             + (f", impact {impact[:20]}" if impact else "") + ", Ensembl VEP"]
    scores = item.get("scores") if isinstance(item.get("scores"), dict) else {}
    for name, s in scores.items():
        if isinstance(s, dict) and finite(s.get("score")):
            call = s.get("call") if isinstance(s.get("call"), str) else ""
            lines.append(f"{str(name)[:40]}: {s['score']:.3f}" + (f" ({call[:40]})" if call else "")
                         + " (model inference; not approved for clinical use)")
    if "AlphaMissense" in scores:
        lines.append(AM_LIMITS)
    return lines


# --------------------------------------------------------------------------- search

def _answer(rec: dict) -> dict:
    """A gene's copy number as a search answer: its result and the sentence that names every
    test (``text``), so an answer says where a result comes from."""
    return {"gene": rec["gene"], "call": rec["call"], "call_text": rec["call_text"],
            "copies": rec["copies"], "entry_ids": rec["entry_ids"], "text": cn_text(rec)}


def search(file: PatientFile, query) -> dict:
    """Plain-word search over the genome views and the variants: "amplified", "deleted", "loss",
    "gain" (every gene that any active test calls so, its result or not: the answer's text says
    which); "burden" or "tmb"; "level A" or "resistance" (CIViC items saved in the file); a
    pathway ("PI3K pathway"); a gene symbol. A query nothing answers gets a note saying so."""
    out = {"variants": [], "genes": [], "pathways": [], "burden": [], "evidence": [],
           "note": None}
    q = query.strip().lower()[:80] if isinstance(query, str) else ""
    if not q:
        return out
    cn = cn_results(file)
    tests = [e for e in dna.samples(file) if not dna.is_copy_number(e)]
    found = {(v["gene"], v["change"]): v for e in tests for v in good_variants(e)}
    if q in CN_WORDS:
        out["genes"] = [_answer(r) for r in cn.values()
                        if any(t["call"] in CN_WORDS[q] for t in r["tests"])]
        uncalled = [g for g, r in cn.items() if not r["stand"]]
        notes = []
        if not cn:
            notes.append("no gene-level copy number in this file: the copy-number view cannot "
                         "answer that")
        elif not out["genes"]:
            notes.append(f"no gene is {q} by a call here")
        if uncalled:
            more = f" and {len(uncalled) - 5:,} more" if len(uncalled) > 5 else ""
            notes.append(f"{count(len(uncalled), 'gene', 'genes')} measured and not called "
                         f"({', '.join(g[:20] for g in uncalled[:5])}{more})")
        out["note"] = "; ".join(notes) or None
        return out
    if "burden" in q or q in ("tmb", "mutation load"):
        out["burden"] = [b for b in (burden(e) for e in tests) if b["measured"]]
        if not out["burden"]:
            out["note"] = "no sample states its call counts: the burden is unknown"
        return out
    level = re.fullmatch(r"level ?([a-e])", q)
    if level or q in ("resistance", "sensitivity"):
        items = [i for g in {g for g, _ in found} for i in civic_items(file, g)]
        out["evidence"] = [i for i in items if (
            str(i.get("level", "")).lower() == level.group(1) if level
            else q in str(i.get("significance", "")).lower())]
        if not out["evidence"]:
            out["note"] = "no CIViC item saved in this file answers that (lookups are on Evidence)"
        return out
    pq = q.removesuffix(" pathway").strip()
    sets = genesets.PATHWAYS.get(file.cancer, {})
    names = list(sets) if isinstance(sets, dict) else []
    out["pathways"] = [p for p in names if pq in p.lower() or any(
        pq == w.strip().lower() for w in re.split(r"[/,]| and ", p))]
    sym = q.upper()
    out["variants"] = [v for (g, _), v in found.items() if g == sym]
    out["genes"] = [_answer(cn[sym])] if sym in cn else []
    out["pathways"] += [p for p in names if sym in sets[p].get("genes", ())
                        and p not in out["pathways"]]
    if not (out["variants"] or out["genes"] or out["pathways"]):
        out["note"] = (f"{query.strip()[:40]!r} is not a variant, copy-number gene or pathway in "
                       "this file; a gene no test covered is unknown here, not normal")
    return out
