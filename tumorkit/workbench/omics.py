"""Omics: a patient's measured RNA, protein and methylation layers. Scores of gene sets a project
supplies, a recorded biomarker beside its gene's own measurement, a subtype call from centroids a
project supplies, promoter methylation of named genes beside their RNA, and cytolytic activity.

A value is observed. A plain mean of measured values (a set score) is observed arithmetic. A call
made from a value against a reference (high or low, a subtype, an immune level) is a model
inference and says its uncertainty. With no reference cohort stated in the entry, no percentile
and no cutoff is given: the value is shown as measured. No centroids, cohort percentiles,
TCGA-fitted cutoffs or probe maps ship (docs/omics.md).

Adapted from MuFFLe++ ``workbench/omics.py`` (MIT): ``centroid_call``, ``set_scores``,
``signed_scores``, ``receptor_lines``, ``methylation_lines``, ``immune_picture`` and ``search``,
for one patient's entries instead of a TCGA cohort, with pure Python in place of pandas.
"""

from __future__ import annotations

import math
import re

from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    OMICS_LAYERS,
    PLACEHOLDER,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    finite,
    show_date,
)
from tumorkit.workbench import Workbench, register
from tumorkit.workbench import omics_sets as data

AGREE, DISAGREE, NO_COMPARISON = "agree", "disagree", "nothing to compare"
CONSISTENT, NOT_CONSISTENT, UNMETHYLATED = "consistent", "not consistent", "unmethylated"
LAYER_NAMES = {"rna": "RNA", "protein": "protein", "methylation": "methylation"}
NO_REFERENCE = "no reference cohort is stated, so no percentile or cutoff can be given"

# Subtype centroids a project supplies: cancer -> scheme -> {"centroids": {subtype: {gene:
# value}}, "source": citation}. None ship (PAM50's genefu table may not be copied: D3).
CENTROIDS: dict[str, dict] = {}
MIN_GENES, MIN_SHARE = 10, 0.5
MIN_GENES_SOURCE = Source(PLACEHOLDER, "half of the centroids' genes or 10 genes, whichever is "
                                       "larger: a placeholder, not a validated minimum")

Z_CUT = 1.0
Z_CUT_SOURCE = Source(PLACEHOLDER, "high or low at one standard deviation from the mean of the "
                                   "entry's stated reference cohort; not calibrated on any "
                                   "recorded status")
NO_CALL_SOURCE = Source(PLACEHOLDER, "the kit's own guard, not a published rule: no subtype is "
                                     "called when the best correlation is 0 or below, or when "
                                     "the top two are equal (to 3 decimals)")
LOW_MARGIN = 0.1
LOW_MARGIN_SOURCE = Source(PLACEHOLDER, "a subtype call whose correlation beats the runner-up "
                                        "by less than 0.1 is borderline (MuFFLe++ LOW_MARGIN)")
METHYLATED = 0.3
METHYLATED_SOURCE = Source(PLACEHOLDER, "a gene-level beta of 0.3 or more is called methylated "
                                        "(MuFFLe++ METHYLATED)")
ZSCORE_SOURCE = Source(LITERATURE, "combined z-score, sum over the square root of the number "
                                   "of genes: " + data.cite("lee2008"))
RANK_SOURCE = Source(LITERATURE, "a simplified within-sample mean rank, after singscore: "
                                 + data.cite("foroutan2018"))
CENTROID_SOURCE = Source(LITERATURE, "nearest centroid by Spearman correlation, the method of "
                                     + data.cite("parker2009"))
CYTOLYTIC_SOURCE = Source(LITERATURE, data.cite(data.CYTOLYTIC["source"]))
M_TO_BETA = Source(LITERATURE, "beta = 2^M / (2^M + 1): " + data.cite("du2010"))


# --------------------------------------------------------------------------- reading entries

def _details(e) -> dict:
    return e.details if isinstance(e.details, dict) else {}


_READ: dict[int, tuple] = {}  # id(entry) -> (entry, values, lower-case name -> name)


def _read(e) -> tuple:
    hit = _READ.get(id(e))
    if hit is not None and hit[0] is e:
        return hit
    v = _details(e).get("values")
    vals = ({k: x for k, x in v.items() if isinstance(k, str) and finite(x)}
            if isinstance(v, dict) else {})
    lower = {}
    for k in vals:
        lower.setdefault(k.lower(), k)
    if len(_READ) >= 16:  # ponytail: a few entries per render; clear rather than track age
        _READ.clear()
    _READ[id(e)] = hit = (e, vals, lower)
    return hit


def values_of(e) -> dict:
    """The entry's values that are finite numbers under text names, read once per entry (the
    same dict is returned each time: do not change it)."""
    return _read(e)[1]


def value_of(e, name: str):
    """The value of a gene or feature, its name matched in any case; None when not measured."""
    _, vals, lower = _read(e)
    key = lower.get(name.lower())
    return None if key is None else vals[key]


def scale_of(e) -> str:
    s = _details(e).get("scale")
    return s if isinstance(s, str) else ""


def stated_reference(e) -> str | None:
    """The reference cohort the entry names, on any scale; None when it names none."""
    ref = _details(e).get("reference")
    name = ref.get("name") if isinstance(ref, dict) else None
    return name.strip() if isinstance(name, str) and name.strip() else None


def reference(e) -> str | None:
    """The cohort a z-score entry is relative to, or None (not z-scores, or no cohort named): the
    only reference a cutoff is ever applied against."""
    return stated_reference(e) if scale_of(e) == "z-score" else None


def reference_text(e) -> str:
    """What the entry says about its reference cohort, as the page shows it."""
    ref, stated = reference(e), stated_reference(e)
    if ref:
        return f"z-scores relative to {ref}"
    if stated:
        return (f"{stated} is stated, but the values are on the {scale_of(e) or 'unstated'} "
                "scale, so no cutoff is applied")
    return "none stated"


def layers(file: PatientFile) -> dict:
    """The latest active omics entry of each layer, in ``OMICS_LAYERS`` order. The latest dated
    entry wins; an undated one only when the layer has no dated entry."""
    out = {}
    for e in by_date(x for x in file.active if x.kind == "omics"):
        layer = _details(e).get("layer")
        if layer in OMICS_LAYERS and (e.date or layer not in out or not out[layer].date):
            out[layer] = e
    return {k: out[k] for k in OMICS_LAYERS if k in out}


def _describe(file, e) -> str:
    d = _details(e)
    bits = [x for x in (d.get("assay"), d.get("sample") and f"sample {d['sample']}")
            if isinstance(x, str) and x]
    where = f" ({', '.join(bits)})" if bits else ""
    return (f"{len(values_of(e)):,} {LAYER_NAMES.get(d.get('layer'), 'omics')} features on the "
            f"{scale_of(e) or 'unstated'} scale{where}, {show_date(file, e.date)}; reference "
            f"cohort: {reference_text(e)}")


# --------------------------------------------------------------------------- scores

def _ranks(values: dict) -> dict:
    """Each feature's within-sample percentile rank, 0 to 100 (ties share their mean rank)."""
    order = sorted(values, key=values.get)
    n, out, i = len(order), {}, 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        pct = 50.0 if n == 1 else 100 * ((i + j) / 2) / (n - 1)
        for k in order[i:j + 1]:
            out[k] = pct
        i = j + 1
    return out


def _members(spec, signed: bool) -> tuple:
    """A set as ({feature: +1 or -1}, [features left out]): genes (a list, or {"genes": [...]})
    or signed members ({feature: sign}, or {"members": {...}}); (None, []) for a shape that is
    neither. A member named twice in different cases counts once (the first spelling); one named
    with both signs is left out, since its sign is not known."""
    if signed:
        m = spec.get("members", spec) if isinstance(spec, dict) else None
        if not isinstance(m, dict):
            return None, []
        pairs = [(k, int(s)) for k, s in m.items() if isinstance(k, str) and s in (1, -1)]
    else:
        genes = spec.get("genes") if isinstance(spec, dict) else spec
        if isinstance(genes, (str, bytes)) or not isinstance(genes, (list, tuple, set, frozenset)):
            return None, []
        pairs = [(g, 1) for g in genes if isinstance(g, str)]
    out, first = {}, {}  # lower-case name -> the spelling kept
    both = []
    for k, s in pairs:
        kept = first.setdefault(k.lower(), k)
        if kept == k and k not in out and kept not in both:
            out[k] = s
        elif kept in out and out[kept] != s:
            both.append(kept)
            del out[kept]
    return out, both


# scales a set is scored on: within-sample ranks of counts follow gene length, and "other",
# beta or M-values say nothing about a gene's expression
SCORED_SCALES = ("tpm", "fpkm", "log2(tpm+1)", "log2", "z-score")


def _scores(entry, sets, signed: bool) -> dict:
    vals, ref, scale, ranks = values_of(entry), reference(entry), scale_of(entry), None
    lower = _read(entry)[2]
    out = {}
    for name, spec in (sets.items() if isinstance(sets, dict) else ()):
        members, both = _members(spec, signed)
        if not members and not both:
            continue
        got = {k: lower[k.lower()] for k in members if k.lower() in lower}  # member -> stored
        if scale not in SCORED_SCALES:
            score, method = None, f"not scored: scale {scale or 'not stated'}"
        elif ref:
            parts = [members[k] * vals[s] for k, s in got.items()]
            score = sum(parts) / math.sqrt(len(parts)) if parts else None
            method = (f"combined z-score of the measured members against {ref}: their sum over "
                      "the square root of their number" + (
                          ", a negative member's subtracted" if signed else ""))
        else:
            ranks = ranks if ranks is not None else _ranks(vals)
            parts = [ranks[s] if members[k] > 0 else 100 - ranks[s] for k, s in got.items()]
            score = sum(parts) / len(parts) if parts else None
            method = (f"mean within-sample percentile rank of the measured members among this "
                      f"sample's {len(vals):,} {scale} values (0 to 100, 50 is the middle"
                      + ("; a negative member counts from the top" if signed else "")
                      + "); no reference cohort")
        out[str(name)] = {"score": None if score is None else round(score, 3),
                          "measured": len(got), "of": len(members), "method": method,
                          "left_out": both, "evidence": OBSERVED}
    return out


def set_scores(entry, sets) -> dict:
    """Per set ({name: genes} or {name: {"genes": genes}}), on the scales in ``SCORED_SCALES``:
    the combined z-score of its measured genes (sum over the square root of their number, Lee et
    al. 2008) when the entry is z-scores against a stated cohort, else their mean within-sample
    percentile rank. Says how many of the set's genes were measured (names matched in any case);
    a set with none measured, or on another scale, has score None. Plain arithmetic on measured
    values: observed."""
    return _scores(entry, sets, signed=False)


def signed_scores(entry, sets) -> dict:
    """As ``set_scores`` for sets whose members carry a sign ({name: {feature: 1 or -1}}): a
    negative member (a negative regulator) is subtracted, or counted from the top of the ranks."""
    return _scores(entry, sets, signed=True)


def _spearman(xs: list, ys: list) -> float | None:
    rx = _ranks(dict(enumerate(xs)))
    ry = _ranks(dict(enumerate(ys)))
    a, b = [rx[i] for i in range(len(xs))], [ry[i] for i in range(len(ys))]
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sab = sum((p - ma) * (q - mb) for p, q in zip(a, b, strict=True))
    saa, sbb = sum((p - ma) ** 2 for p in a), sum((q - mb) ** 2 for q in b)
    return None if saa == 0 or sbb == 0 else sab / math.sqrt(saa * sbb)


def centroid_call(values, centroids) -> dict | None:
    """The nearest centroid by Spearman correlation (the method of Parker et al. 2009) over the
    genes measured in ``values`` and present in every centroid (``centroids``: {name: {gene:
    value}}). Returns the call, every correlation (best first), the margin from the best to the
    runner-up, the genes used (``genes``) of the centroids' genes (``of``) and those not
    measured (``missing``). The call is None, and ``why`` says which reason, when too few genes
    are measured (``needed``), when the values or the centroids do not vary, when the best
    correlation is 0 or below (the sample correlates with no centroid), or when the top two
    correlations are equal to 3 decimals (a tie); the last two are the kit's own guard
    (``NO_CALL_SOURCE``). None for fewer than two usable centroids or input of the wrong shape.
    Valid only on median-centred values; gene names are matched in any case."""
    if not isinstance(values, dict) or not isinstance(centroids, dict):
        return None
    x = {}
    for k, v in values.items():
        if isinstance(k, str) and finite(v):
            x.setdefault(k.lower(), v)
    cents = {str(s): {g.lower(): v for g, v in c.items() if isinstance(g, str) and finite(v)}
             for s, c in centroids.items() if isinstance(c, dict)}
    if len(cents) < 2:
        return None
    spell = {g.lower(): g for c in centroids.values() if isinstance(c, dict)
             for g in c if isinstance(g, str)}
    pool = sorted(set.intersection(*(set(c) for c in cents.values())))
    genes = [g for g in pool if g in x]
    need = needed(len(pool))
    out = {"call": None, "genes": len(genes), "of": len(pool),
           "missing": [spell[g] for g in pool if g not in x], "needed": need}
    if len(genes) < need:
        return {**out, "why": f"{len(genes)} of {len(pool)} centroid genes measured; a call needs "
                              f"at least {need} ({MIN_GENES_SOURCE.cite})"}
    xs = [x[g] for g in genes]
    cor = {s: r for s, c in cents.items()
           if (r := _spearman(xs, [c[g] for g in genes])) is not None}
    if len(cor) < 2:
        return {**out, "why": "the measured values or the centroids do not vary"}
    order = sorted(cor, key=lambda s: -cor[s])
    shown = {s: round(cor[s], 3) + 0.0 for s in order}  # + 0.0 turns -0.0 into 0.0
    best, second = shown[order[0]], shown[order[1]]
    if best <= 0:  # the kit's own guard (NO_CALL_SOURCE), not a published rule
        return {**out, "cor": shown, "why": "the sample correlates with no centroid (best "
                                            f"{_signed(best)})"}
    if best == second:
        return {**out, "cor": shown, "why": f"a tie between {order[0]} and {order[1]} "
                                            f"({_signed(best)})"}
    return {**out, "call": order[0], "cor": shown, "margin": round(best - second, 3)}


def _signed(x: float) -> str:
    """A correlation with its sign, 0 without one: "+0.42", "-0.10", "0.00"."""
    return "0.00" if round(x, 2) == 0 else f"{x:+.2f}"


def needed(of: int) -> int:
    """The genes a subtype call needs: half the centroids' genes or ``MIN_GENES``, the larger."""
    return max(MIN_GENES, math.ceil(MIN_SHARE * of))


def subtypes(file: PatientFile) -> list[dict]:
    """One row per centroid scheme supplied for the file's cancer (``CENTROIDS``): the call on
    the latest RNA layer, or why none is made (no RNA, not z-scores against a stated cohort, too
    few genes)."""
    rna = layers(file).get("rna")
    out = []
    for scheme, s in CENTROIDS.get(file.cancer, {}).items():
        s = s if isinstance(s, dict) else {}
        row = {"scheme": str(scheme), "source": str(s.get("source", "")),
               "entry_id": rna.id if rna else None, "call": None}
        if rna is None:
            row["why"] = "no RNA layer in this file"
        elif not reference(rna):
            row["why"] = ("centroids compare median-centred values: the RNA layer must be "
                          "z-scores against a stated reference cohort")
        else:
            call = centroid_call(values_of(rna), s.get("centroids"))
            row.update(call or {"why": "the centroids are not usable (fewer than two, or not "
                                       "gene: value tables)"})
            if row.get("call"):
                row["borderline"] = row["margin"] < LOW_MARGIN
        out.append(row)
    return out


# --------------------------------------------------------------------------- recorded markers

_NEG, _POS = re.compile(r"\bneg", re.I), re.compile(r"\bpos", re.I)


def _positive(value: str) -> bool | None:
    return False if _NEG.search(value) else True if _POS.search(value) else None


def recorded(file: PatientFile) -> dict:
    """Marker -> (value, where it is recorded, entry id or None, its date or None): the profile's
    biomarkers (dated by the version that set them), then each report's facts in date order (the
    newest report wins)."""
    names = {m.lower(): m for m in data.MARKERS.get(file.cancer, {})}
    out = {}
    markers = file.profile.get("biomarkers")
    set_in = next((v for v in reversed(file.versions) if "biomarkers" in v.profile), None)
    # the profile's date is when it was typed in, not a date in the patient's course
    where = (f"the profile, set in version {set_in.n} on {str(set_in.created)[:10]}" if set_in
             else "the profile")
    for k, v in (markers.items() if isinstance(markers, dict) else ()):
        if isinstance(k, str) and k.strip().lower() in names and isinstance(v, str) and v.strip():
            out[names[k.strip().lower()]] = (v.strip()[:40], where, None, None)
    for e in by_date(x for x in file.active if x.kind in ("document", "pathology")):
        facts = _details(e).get("facts")
        for f in facts if isinstance(facts, (list, tuple)) else ():
            name = f.get("name") if isinstance(f, dict) else None
            value = f.get("value") if isinstance(f, dict) else None
            if isinstance(name, str) and name.lower() in names and isinstance(value, str):
                out[names[name.lower()]] = (value.strip()[:40], e.name[:40], e.id, e.date)
    return out


def _level(z: float) -> str:
    return "high" if z >= Z_CUT else "low" if z <= -Z_CUT else "between"


def _protein_feature(vals: dict, targets) -> str | None:
    want = {re.sub(r"[^A-Z0-9]", "", t.upper()) for t in targets}
    return next((k for k in vals if re.sub(r"[^A-Z0-9]", "", k.upper()) in want), None)


def marker_lines(file: PatientFile) -> list[dict]:
    """Each recorded biomarker of the file's cancer (``omics_sets.MARKERS``) beside its gene's RNA
    and its protein, one line per layer present. High or low only when the layer is z-scores
    against a stated cohort (placeholder cutoff, a model inference); otherwise the value is shown
    as measured and nothing is compared."""
    found, out = layers(file), []
    rec = recorded(file)
    for marker, spec in data.MARKERS.get(file.cancer, {}).items():
        value, where, report_id, rec_date = rec.get(marker, ("", "", None, None))
        on = f" ({show_date(file, rec_date)})" if report_id else ""  # a report's own date
        said = f"{marker} recorded {value} in {where}{on}" if where else f"{marker} not recorded"
        for layer in ("rna", "protein"):
            e = found.get(layer)
            if e is None:
                continue
            vals = values_of(e)
            feature = (_read(e)[2].get(spec["rna"].lower()) if layer == "rna" else
                       _protein_feature(vals, spec["protein"]))
            name = (f"{spec['rna']} RNA" if layer == "rna" else
                    f"{feature or spec['protein'][0]} protein")
            name += f" (sample of {show_date(file, e.date)})"
            line = {"marker": marker, "layer": layer, "compare": f"recorded vs {layer}",
                    "entry_id": e.id, "date": e.date, "recorded_date": rec_date,
                    "value": None, "call": None,
                    "check": ("the specimen and its tumour content; RNA is not protein"
                              if layer == "rna" else "an array reads the whole sample's "
                              "lysate, immunohistochemistry the tumour cells"),
                    "evidence": OBSERVED}
            ref = reference(e)
            if feature is None or feature not in vals:
                line.update(status=NO_COMPARISON, text=f"{said}; {name} not measured.")
            elif not ref:
                line.update(value=vals[feature], status=NO_COMPARISON,
                            text=f"{said}; {name} {vals[feature]:g} ({scale_of(e)}): "
                                 f"{NO_REFERENCE}.")
            else:
                z, level = vals[feature], _level(vals[feature])
                pos = _positive(value)
                if pos is None:
                    status, tail = NO_COMPARISON, (
                        "nothing recorded to compare with" if not where else
                        "the recorded value is not a positive or negative status")
                elif level == "between":
                    status, tail = NO_COMPARISON, "between the cutoffs, no call to compare"
                elif pos == (level == "high"):
                    status, tail = AGREE, "they agree"
                else:
                    status, tail = DISAGREE, "they disagree, for clinician review"
                line.update(value=z, call=level, status=status, evidence=INFERENCE,
                            uncertainty="a placeholder cutoff of one standard deviation; the "
                                        "reference cohort's own spread and the sample's tumour "
                                        "content are not known here",
                            text=f"{said}; {name} z-score {z:+.2f} against {ref}: {level} (at "
                                 f"{Z_CUT:g} SD, a placeholder cutoff); {tail}.")
            out.append(line)
    return out


# --------------------------------------------------------------------------- methylation

def _beta(e) -> dict | None:
    """The methylation entry's values as betas, or None when its scale is not beta or M-value."""
    _, vals, lower = _read(e)
    scale = scale_of(e)
    if scale not in ("beta", "m-value"):
        return None
    out = {}
    for low, k in lower.items():  # keyed by the lower-case name, for a lookup in any case
        m = vals[k]
        out[low] = m if scale == "beta" else (1 / (1 + 2 ** -m) if m > -1000 else 0.0)
    return out


def methylation_lines(file: PatientFile) -> list[dict]:
    """One line per gene the cancer's data names (``omics_sets.METHYLATION``): its gene-level
    beta, methylated or not at ``METHYLATED`` (placeholder), and its RNA beside it. Whether the
    two are consistent with silencing is read only when the RNA is z-scores against a stated
    cohort, and then as a hypothesis."""
    genes = data.METHYLATION.get(file.cancer, {})
    found = layers(file)
    e = found.get("methylation")
    if e is None or not genes:
        return []
    betas, rna = _beta(e), found.get("rna")
    rref = reference(rna) if rna else None
    out = []
    for gene, spec in genes.items():
        r = value_of(rna, gene) if rna else None
        line = {"gene": gene, "entry_id": e.id, "date": e.date, "beta": None,
                "methylated": None, "rna": r, "status": NO_COMPARISON,
                "why": spec["why"], "source": data.cite(spec["source"]), "evidence": OBSERVED}
        if betas is None:
            line["text"] = (f"{gene}: the methylation layer is on the {scale_of(e) or 'unstated'} "
                            "scale, not beta or M-value; not read.")
            out.append(line)
            continue
        if gene.lower() not in betas:
            line["text"] = f"{gene} promoter not measured in the methylation layer."
            out.append(line)
            continue
        beta = betas[gene.lower()]
        meth = beta >= METHYLATED
        head = (f"{gene} {'methylated' if meth else 'unmethylated'} (beta {beta:.2f}; the "
                f"cutoff, a placeholder, is {METHYLATED:g})")
        if r is None:
            status, tail = NO_COMPARISON, "RNA not measured"
        elif not rref:
            status, tail = NO_COMPARISON, f"RNA {r:g} ({scale_of(rna)}): {NO_REFERENCE}"
        elif spec.get("transcript"):
            status = NO_COMPARISON
            tail = (f"RNA z-score {r:+.2f}, but the RNA layer reads the whole gene and this "
                    f"promoter one transcript, {spec['transcript']}: it cannot confirm silencing")
        elif meth:
            low = _level(r) == "low"
            status = CONSISTENT if low else NOT_CONSISTENT
            tail = (f"RNA z-score {r:+.2f} against {rref} (low at {Z_CUT:g} SD, a "
                    "placeholder): " + (
                "consistent with silencing, which it does not prove" if low else
                "not consistent with silencing (part of the sample unmethylated, another "
                "promoter in use, or the call itself)"))
        else:
            status = UNMETHYLATED
            tail = f"RNA z-score {r:+.2f} against {rref}"
        line.update(beta=beta, methylated=meth, status=status, text=f"{head}; {tail}.",
                    evidence=HYPOTHESIS if status in (CONSISTENT, NOT_CONSISTENT) else OBSERVED)
        out.append(line)
    return out


# --------------------------------------------------------------------------- immune

def immune(file: PatientFile) -> dict:
    """Cytolytic activity (Rooney et al. 2015: the geometric mean of GZMA and PRF1 in TPM, 0.01
    offset) on the latest RNA layer, if it is TPM or log2(TPM+1). A model inference of immune
    cytolytic activity; with no reference cohort it is never called high or low."""
    cyt, rna = data.CYTOLYTIC, layers(file).get("rna")
    genes = cyt["genes"]
    out = {"evidence": INFERENCE, "score": None, "genes": genes, "measured": 0,
           "of": len(genes), "source": CYTOLYTIC_SOURCE.cite, "entry_id": rna.id if rna else None,
           "uncertainty": "not estimable from one sample; a bulk sample mixes tumour, stroma and "
                          "immune cells", "why": ""}
    if rna is None:
        return {**out, "why": "no RNA layer in this file"}
    scale = scale_of(rna)
    if scale not in ("tpm", "log2(tpm+1)"):
        return {**out, "why": f"defined on TPM; this RNA layer is on the {scale or 'unstated'} "
                              "scale"}
    tpm = {}
    for g in genes:
        v = value_of(rna, g)
        if v is not None and scale == "log2(tpm+1)":
            v = 2 ** v - 1 if 0 <= v < 1000 else None
        if v is not None:
            tpm[g] = v
    got = [g for g in genes if g in tpm and tpm[g] >= 0]
    out["measured"] = len(got)
    if len(got) < len(genes):
        return {**out, "why": f"{len(got)} of {len(genes)} genes ({', '.join(genes)}) measured"}
    score = math.prod(tpm[g] + cyt["offset"] for g in genes) ** (1 / len(genes))
    return {**out, "score": round(score, 3),
            "text": f"Cytolytic activity {score:.2f} (geometric mean of {' and '.join(genes)} "
                    f"in TPM, Rooney et al. 2015); {NO_REFERENCE}, so it is not called high or "
                    "low."}


# --------------------------------------------------------------------------- search

def _items(file: PatientFile) -> list[dict]:
    """Every line this workbench writes, as {kind, name, text}."""
    out = [{"kind": "marker", "name": f"{x['marker']} {x['layer']}", "text": x["text"]}
           for x in marker_lines(file)]
    out += [{"kind": "methylation", "name": x["gene"], "text": x["text"]}
            for x in methylation_lines(file)]
    rna = layers(file).get("rna")
    if rna is not None:
        for name, s in set_scores(rna, sets_for(file)).items():
            out.append({"kind": "set", "name": name, "text": set_text(name, s)})
    imm = immune(file)
    out.append({"kind": "immune", "name": "cytolytic activity",
                "text": imm.get("text") or f"Cytolytic activity not scored: {imm['why']}."})
    out += [{"kind": "subtype", "name": s["scheme"], "text": subtype_text(s)}
            for s in subtypes(file)]
    return out


def search(file: PatientFile, query: str) -> dict:
    """Lines and measured values matching every word of ``query`` (a word matches where a word
    starts: "methylated" does not find "unmethylated"); a feature name is matched whole, in any
    case. No hit: an answer that says where else to look."""
    q = str(query or "").strip()[:200]
    items = _items(file)
    if not q:
        return {"hits": items, "note": None}
    words = q.lower().split()
    rx = [re.compile(rf"\b{re.escape(w)}") for w in words]
    hits = [i for i in items if all(r.search(f"{i['name']} {i['text']}".lower()) for r in rx)]
    for layer, e in layers(file).items():
        for k, v in values_of(e).items():
            if k.lower() in words:
                hits.append({"kind": "value", "name": k, "entry_id": e.id,
                             "text": f"{k} {v:g} ({LAYER_NAMES[layer]}, {scale_of(e)}, "
                                     f"{show_date(file, e.date)})"})
    note = None if hits else (f"{q[:40]!r} is not in this file's omics layers. Mutations and copy "
                              "number: the sequencing workbench; markers in blood: the labs "
                              "workbench.")
    return {"hits": hits, "note": note}


# --------------------------------------------------------------------------- findings, alerts

def sets_for(file: PatientFile) -> dict:
    """The gene sets a project supplies for every cancer and for the file's cancer."""
    return {**data.SETS.get("general", {}), **data.SETS.get(file.cancer, {})}


def set_text(name: str, s: dict) -> str:
    part = "" if s["measured"] == s["of"] else " (a score on part of the set)"
    score = "not scored" if s["score"] is None else f"score {s['score']:g}"
    both = s.get("left_out") or []
    out = "".join(f"; {g} is listed with both signs and is left out" for g in both[:5])
    return (f"{name}: {score}, {s['measured']} of {s['of']} genes measured{part}{out}; "
            f"{s['method']}.")


def subtype_text(s: dict) -> str:
    if not s.get("call"):
        return f"{s['scheme']}: no call ({s['why']})."
    others = ", ".join(f"{k} {_signed(v)}" for k, v in s["cor"].items())
    missing = s.get("missing") or []
    gone = (f"; {len(missing)} not measured ({', '.join(missing[:5])}"
            + (", ..." if len(missing) > 5 else "") + ")") if missing else ""
    return (f"{s['scheme']}: nearest centroid {s['call']} over {s['genes']} of {s['of']} "
            f"centroid genes{gone} (Spearman {others}; margin {s['margin']:.2f}"
            + (f", borderline: under {LOW_MARGIN:g}, a placeholder cutoff"
               if s.get("borderline") else "") + ").")


def review(file: PatientFile) -> list[dict]:
    """The lines a clinician should look at first, though no alert is raised (their cutoffs are
    placeholders): each marker line that disagrees, then each borderline subtype call. Each is
    {kind, key, text, evidence, entry_id}."""
    out = [{"kind": "marker", "key": f"omics:marker:{x['marker']}:{x['layer']}",
            "text": x["text"], "evidence": x["evidence"], "entry_id": x["entry_id"]}
           for x in marker_lines(file) if x["status"] == DISAGREE]
    out += [{"kind": "subtype", "key": f"omics:subtype:{s['scheme']}", "text": subtype_text(s),
             "evidence": INFERENCE, "entry_id": s["entry_id"]}
            for s in subtypes(file) if s.get("borderline")]
    return out


def findings(file: PatientFile) -> list[Finding]:
    """In the order a clinician reads them, so the card and the summary carry the first: marker
    lines that disagree, subtype calls, the other marker and methylation lines, then the layers,
    set scores and cytolytic activity."""
    found = layers(file)
    markers = [Finding(f"omics:marker:{x['marker']}:{x['layer']}", x["text"], x["evidence"],
                       "omics", (x["entry_id"],),
                       {"value": x["value"], "status": x["status"],
                        **({"uncertainty_note": x["uncertainty"]} if x.get("uncertainty")
                           else {})})
               for x in marker_lines(file)]
    calls = [Finding(f"omics:subtype:{s['scheme']}", subtype_text(s), INFERENCE, "omics",
                     (s["entry_id"],),
                     {"call": s["call"], "margin": s["margin"], "genes": s["genes"],
                      "of": s["of"], "missing": len(s["missing"]),
                      "uncertainty_note": "a rank correlation to each centroid; the margin is "
                                          "the distance to the runner-up"})
             for s in subtypes(file) if s.get("call")]
    # a tie, or no correlation above 0: the same key as a call, so a comparison of versions
    # sees a call turn into no call
    calls += [Finding(f"omics:subtype:{s['scheme']}", subtype_text(s), INFERENCE, "omics",
                      (s["entry_id"],), {"call": None, "why": s["why"], "cor": s["cor"]})
              for s in subtypes(file) if not s.get("call") and s.get("cor")]
    meth = [Finding(f"omics:methylation:{x['gene']}", x["text"], x["evidence"], "omics",
                    (x["entry_id"],), {"value": x["beta"], "status": x["status"],
                                       "source": x["source"]})
            for x in methylation_lines(file)]
    rest = [Finding(f"omics:layer:{layer}", f"{_describe(file, e).capitalize()}.", OBSERVED,
                    "omics", (e.id,), {"features": len(values_of(e))})
            for layer, e in found.items()]
    rna = found.get("rna")
    if rna is not None:
        rest += [Finding(f"omics:set:{name}", set_text(name, s), OBSERVED, "omics", (rna.id,),
                         {"value": s["score"], "measured": s["measured"], "of": s["of"]})
                 for name, s in set_scores(rna, sets_for(file)).items()]
    imm = immune(file)
    if imm["score"] is not None:
        rest.append(Finding("omics:immune:cytolytic", imm["text"], INFERENCE, "omics",
                            (imm["entry_id"],), {"value": imm["score"],
                                                 "uncertainty_note": imm["uncertainty"]}))
    disagree = [f for f in markers if f.detail["status"] == DISAGREE]
    return (disagree + calls + [f for f in markers if f.detail["status"] != DISAGREE] + meth
            + rest)


def alerts(file: PatientFile) -> list[Alert]:
    """None. Every call this workbench makes rests on a placeholder cutoff (the marker's 1 SD, the
    subtype's margin), and no alert rests on a placeholder (lead ruling, wave 2 fix round 1):
    a marker disagreement or a borderline subtype stays a line for clinician review. An alert
    comes back with a calibrated or published cutoff."""
    return []


def summary(file: PatientFile) -> dict:
    found = layers(file)
    if not found:
        return {"headline": "No omics", "lines": [], "count": 0}
    names = ", ".join(LAYER_NAMES[k] for k in found)
    return {"headline": f"{names} ({len(found)} layer{'s' if len(found) != 1 else ''})",
            "lines": [f.text for f in findings(file)][:6],
            "count": sum(1 for e in file.active if e.kind == "omics")}


def methods() -> list[dict]:
    every = "every cancer"
    scales = ", ".join(SCORED_SCALES)
    rows = [("set score: combined z-score of the measured genes, their sum over the square root "
             "of their number (z-scores against a stated cohort)", ZSCORE_SOURCE, every),
            (f"set score: mean within-sample percentile rank (no reference cohort; scales "
             f"{scales} only)", RANK_SOURCE, every),
            ("subtype: nearest centroid, on centroids a project supplies", CENTROID_SOURCE,
             "the cancers a project supplies centroids for"),
            (f"subtype: no call below half the centroids' genes or {MIN_GENES} genes",
             MIN_GENES_SOURCE, every),
            ("subtype: no call at a best correlation of 0 or below, or at a tie for the best "
             "(the kit's own guard)", NO_CALL_SOURCE, every),
            ("subtype call borderline under a margin of 0.1 (a line, never an alert)",
             LOW_MARGIN_SOURCE, every),
            ("marker high or low, and RNA low beside a methylated promoter, at one standard "
             "deviation of the reference cohort (a line, never an alert)", Z_CUT_SOURCE,
             "cancers with marker or methylation data: "
             + ", ".join(sorted(set(data.MARKERS) | set(data.METHYLATION)))),
            ("promoter methylated from a beta of 0.3", METHYLATED_SOURCE,
             ", ".join(data.METHYLATION)),
            ("M-value to beta", M_TO_BETA, every),
            ("cytolytic activity: geometric mean of GZMA and PRF1 in TPM", CYTOLYTIC_SOURCE,
             every)]
    out = [{"rule": r, "source": s, "status": IMPLEMENTED, "applies_to": a} for r, s, a in rows]
    for cancer, genes in data.METHYLATION.items():
        for gene, spec in genes.items():
            out.append({"rule": f"{gene} promoter read: {spec['why']}",
                        "source": Source(LITERATURE, data.cite(spec["source"])),
                        "status": IMPLEMENTED, "applies_to": cancer})
    for cancer, sets in data.SETS.items():
        for name, spec in sets.items():
            out.append({"rule": f"gene set {name}", "source": Source(LITERATURE, str(
                spec.get("source", "") if isinstance(spec, dict) else "")),
                "status": IMPLEMENTED, "applies_to": cancer})
    return out


WORKBENCH = register(Workbench(
    key="omics", title="Omics", kinds=("omics",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.omics:render"))
