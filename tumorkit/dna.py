"""Allele-fraction arithmetic and sample readers shared by the DNA workbenches (sequencing, ctDNA,
evolution), so each reads a sample's type and computes an interval or a cell fraction one way.

Every function here takes what a file holds and never raises on bad input: a value it cannot use
gives None (or an empty answer). What they compute from read counts, purity and copy number is a
model inference; the caller labels it so and shows its assumptions.
"""

from __future__ import annotations

import math

from tumorkit.model import MAX_READS, SAMPLE_TYPES, PatientFile, by_date, finite, whole


def sample_type(entry) -> str:
    """The sample type a sequencing entry states (tissue, plasma, other), or "" when it states
    none. Not stated is never read as tissue."""
    details = getattr(entry, "details", None)
    value = details.get("sample_type") if isinstance(details, dict) else None
    return value if isinstance(value, str) and value in SAMPLE_TYPES else ""


def samples(file: PatientFile, types=None) -> list:
    """The active sequencing entries in date order (undated last). ``types``: keep only these
    sample types, with "" for not stated; ``("tissue", "")`` is tissue and not-stated samples, and
    one string such as ``"plasma"`` is that one type."""
    out = [e for e in file.active if e.kind == "sequencing"]
    if types is not None:
        keep = {types} if isinstance(types, str) else set(types)
        out = [e for e in out if sample_type(e) in keep]
    return by_date(out)


def is_copy_number(entry) -> bool:
    """True for a copy-number test: no variants, and copy number or segments. Such an entry is
    not a variant test that found nothing."""
    d = getattr(entry, "details", None)
    if getattr(entry, "kind", "") != "sequencing" or not isinstance(d, dict):
        return False
    variants = d.get("variants")
    return (isinstance(variants, (list, tuple)) and not variants
            and any(isinstance(d.get(k), (list, tuple)) and len(d[k]) > 0
                    for k in ("copy_number", "segments")))


def wilson(alt, depth, z: float = 1.96) -> tuple[float, float] | None:
    """The Wilson score interval of an allele fraction from read counts (95% with z = 1.96;
    Wilson EB, J Am Stat Assoc 1927;22:209-212). A depth of 0 gives (0, 1): the reads say
    nothing. None for counts that are not whole numbers with 0 <= alt <= depth <= MAX_READS
    (the contract's bound on a read count), or a z that is not a finite number above 0. Adapted
    from MuFFLe++ ``workbench/genome.wilson``."""
    if not (whole(alt) and whole(depth) and alt <= depth <= MAX_READS
            and finite(z) and z > 0 and finite(z * z)):
        return None  # beyond MAX_READS, depth * depth below overflows a float
    if depth == 0:
        return (0.0, 1.0)
    p, zz = alt / depth, z * z
    half = z * math.sqrt(p * (1 - p) / depth + zz / (4 * depth * depth)) / (1 + zz / depth)
    mid = (p + zz / (2 * depth)) / (1 + zz / depth)
    return (max(0.0, mid - half), min(1.0, mid + half))


def _purity(x) -> bool:
    return finite(x) and 0 < x <= 1


def clonal_range(purity, copies) -> tuple[float, float] | None:
    """The allele fraction a clonal mutation would show at this purity and total tumor copy
    number, from one mutant copy to all of them: f = purity x m / (purity x copies + 2 x
    (1 - purity)) (the ABSOLUTE relation, Carter et al. Nat Biotechnol 2012;30:413-21,
    doi 10.1038/nbt.2203; normal cells diploid). None for a purity that is None, not finite, not
    above 0 or above 1 (nothing divides by a zero purity), and for fewer than one copy. A plasma
    sample's tumor_fraction is not a purity and is not taken here. Adapted from MuFFLe++
    ``workbench/genome.clonal_range``."""
    if not (_purity(purity) and finite(copies) and copies >= 1):
        return None
    denom = purity * copies + 2 * (1 - purity)
    return (purity / denom, purity * copies / denom)


def ccf(vaf, purity, copies, multiplicity=1) -> float | None:
    """The cancer cell fraction of a mutation: CCF = vaf x (purity x copies + 2 x (1 - purity))
    / (purity x multiplicity), with copies the total tumor copy number at the locus and normal
    cells diploid: the ABSOLUTE relation (Carter et al. 2012) solved for the cell fraction, as
    in McGranahan et al. Science 2016;351:1463-1469 and the kit's research note on longitudinal
    analytics, section 2.6. A diploid heterozygous mutation gives 2 x vaf / purity. Not capped
    at 1: a value above 1 says the purity or the copy number is likely off. None for a vaf
    outside 0..1, a purity that is None, not finite, not above 0 or above 1 (nothing divides by
    a zero purity), or a multiplicity that is not a whole number from 1 to the copies."""
    if not (finite(vaf) and 0 <= vaf <= 1 and _purity(purity) and finite(copies)
            and whole(multiplicity) and 1 <= multiplicity <= copies):
        return None
    return vaf * (purity * copies + 2 * (1 - purity)) / (purity * multiplicity)
