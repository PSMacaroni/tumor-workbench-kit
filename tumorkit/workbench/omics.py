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
MIN_GENES = 3  # a rank correlation over fewer genes says nothing

Z_CUT = 1.0
Z_CUT_SOURCE = Source(PLACEHOLDER, "high or low at one standard deviation from the mean of the "
                                   "entry's stated reference cohort; not calibrated on any "
                                   "recorded status")
LOW_MARGIN = 0.1
LOW_MARGIN_SOURCE = Source(PLACEHOLDER, "a subtype call whose correlation beats the runner-up "
                                        "by less than 0.1 is borderline (MuFFLe++ LOW_MARGIN)")
METHYLATED = 0.3
METHYLATED_SOURCE = Source(PLACEHOLDER, "a gene-level beta of 0.3 or more is called methylated "
                                        "(MuFFLe++ METHYLATED)")
ZSCORE_SOURCE = Source(LITERATURE, "z-score averaging: " + data.cite("lee2008"))
RANK_SOURCE = Source(LITERATURE, "a simplified within-sample mean rank, after singscore: "
                                 + data.cite("foroutan2018"))
CENTROID_SOURCE = Source(LITERATURE, "nearest centroid by Spearman correlation, the method of "
                                     + data.cite("parker2009"))
CYTOLYTIC_SOURCE = Source(LITERATURE, data.cite(data.CYTOLYTIC["source"]))
M_TO_BETA = Source(LITERATURE, "beta = 2^M / (2^M + 1): " + data.cite("du2010"))


# --------------------------------------------------------------------------- reading entries

def _details(e) -> dict:
    return e.details if isinstance(e.details, dict) else {}


def values_of(e) -> dict:
    """The entry's values that are finite numbers under text names."""
    v = _details(e).get("values")
    if not isinstance(v, dict):
        return {}
    return {k: x for k, x in v.items() if isinstance(k, str) and finite(x)}


def scale_of(e) -> str:
    s = _details(e).get("scale")
    return s if isinstance(s, str) else ""


def reference(e) -> str | None:
    """The cohort a z-score entry is relative to, or None (not z-scores, or no cohort named)."""
    ref = _details(e).get("reference")
    name = ref.get("name") if isinstance(ref, dict) else None
    if scale_of(e) == "z-score" and isinstance(name, str) and name.strip():
        return name.strip()
    return None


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
    d, ref = _details(e), reference(e)
    bits = [x for x in (d.get("assay"), d.get("sample") and f"sample {d['sample']}")
            if isinstance(x, str) and x]
    where = f" ({', '.join(bits)})" if bits else ""
    return (f"{len(values_of(e)):,} {LAYER_NAMES.get(d.get('layer'), 'omics')} features on the "
            f"{scale_of(e) or 'unstated'} scale{where}, {show_date(file, e.date)}; "
            + (f"relative to {ref}" if ref else "no reference cohort stated"))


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


def _members(spec, signed: bool) -> dict | None:
    """A set as {feature: +1 or -1}: genes (a list, or {"genes": [...]}) or signed members ({
    feature: sign}, or {"members": {...}}); None for a shape that is neither."""
    if signed:
        m = spec.get("members", spec) if isinstance(spec, dict) else None
        if not isinstance(m, dict):
            return None
        return {k: int(s) for k, s in m.items() if isinstance(k, str) and s in (1, -1)}
    genes = spec.get("genes") if isinstance(spec, dict) else spec
    if isinstance(genes, (str, bytes)) or not isinstance(genes, (list, tuple, set, frozenset)):
        return None
    return {g: 1 for g in genes if isinstance(g, str)}


def _scores(entry, sets, signed: bool) -> dict:
    vals, ref, ranks = values_of(entry), reference(entry), None
    out = {}
    for name, spec in (sets.items() if isinstance(sets, dict) else ()):
        members = _members(spec, signed)
        if not members:
            continue
        got = [k for k in members if k in vals]
        if ref:
            parts = [members[k] * vals[k] for k in got]
            method = (f"mean of the measured members' z-scores against {ref}"
                      + (", a negative member's subtracted" if signed else "")
                      + " (z-score averaging)")
        else:
            ranks = ranks if ranks is not None else _ranks(vals)
            parts = [ranks[k] if members[k] > 0 else 100 - ranks[k] for k in got]
            method = (f"mean within-sample percentile rank of the measured members among this "
                      f"sample's {len(vals):,} features (0 to 100, 50 is the middle"
                      + ("; a negative member counts from the top" if signed else "")
                      + "); no reference cohort")
        out[str(name)] = {"score": round(sum(parts) / len(parts), 3) if parts else None,
                          "measured": len(got), "of": len(members), "method": method,
                          "evidence": OBSERVED}
    return out


def set_scores(entry, sets) -> dict:
    """Per set ({name: genes} or {name: {"genes": genes}}): the mean of its measured genes'
    z-scores when the entry is z-scores against a stated cohort (Lee et al. 2008), else their
    mean within-sample percentile rank. Says how many of the set's genes were measured; a set
    with none measured has score None. Plain arithmetic on measured values: observed."""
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
    runner-up and the number of genes; None with fewer than ``MIN_GENES`` genes, fewer than two
    usable centroids, or input of the wrong shape. Valid only on median-centred values."""
    if not isinstance(values, dict) or not isinstance(centroids, dict):
        return None
    x = {k: v for k, v in values.items() if isinstance(k, str) and finite(v)}
    cents = {str(s): {g: v for g, v in c.items() if isinstance(g, str) and finite(v)}
             for s, c in centroids.items() if isinstance(c, dict)}
    if len(cents) < 2:
        return None
    genes = sorted(set(x).intersection(*cents.values()))
    if len(genes) < MIN_GENES:
        return None
    xs = [x[g] for g in genes]
    cor = {s: r for s, c in cents.items()
           if (r := _spearman(xs, [c[g] for g in genes])) is not None}
    if len(cor) < 2:
        return None
    order = sorted(cor, key=lambda s: -cor[s])
    return {"call": order[0], "cor": {s: round(cor[s], 3) for s in order},
            "margin": round(cor[order[0]] - cor[order[1]], 3), "genes": len(genes)}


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
            row.update(call or {"why": f"fewer than {MIN_GENES} of the centroids' genes measured, "
                                       "or the centroids are not usable"})
            if call:
                row["borderline"] = call["margin"] < LOW_MARGIN
        out.append(row)
    return out


# --------------------------------------------------------------------------- recorded markers

_NEG, _POS = re.compile(r"\bneg", re.I), re.compile(r"\bpos", re.I)


def _positive(value: str) -> bool | None:
    return False if _NEG.search(value) else True if _POS.search(value) else None


def recorded(file: PatientFile) -> dict:
    """Marker -> (value, where it is recorded, entry id or None): the profile's biomarkers, then
    each report's facts in date order (the newest report wins)."""
    names = {m.lower(): m for m in data.MARKERS.get(file.cancer, {})}
    out = {}
    markers = file.profile.get("biomarkers")
    for k, v in (markers.items() if isinstance(markers, dict) else ()):
        if isinstance(k, str) and k.strip().lower() in names and isinstance(v, str) and v.strip():
            out[names[k.strip().lower()]] = (v.strip()[:40], "the profile", None)
    for e in by_date(x for x in file.active if x.kind in ("document", "pathology")):
        facts = _details(e).get("facts")
        for f in facts if isinstance(facts, (list, tuple)) else ():
            name = f.get("name") if isinstance(f, dict) else None
            value = f.get("value") if isinstance(f, dict) else None
            if isinstance(name, str) and name.lower() in names and isinstance(value, str):
                out[names[name.lower()]] = (value.strip()[:40],
                                            f"{e.name[:40]} ({show_date(file, e.date)})", e.id)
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
        value, where, _ = rec.get(marker, ("", "", None))
        said = f"{marker} recorded {value} in {where}" if where else f"{marker} not recorded"
        for layer in ("rna", "protein"):
            e = found.get(layer)
            if e is None:
                continue
            vals = values_of(e)
            feature = spec["rna"] if layer == "rna" else _protein_feature(vals, spec["protein"])
            name = (f"{spec['rna']} RNA" if layer == "rna" else
                    f"{feature or spec['protein'][0]} protein")
            line = {"marker": marker, "layer": layer, "compare": f"recorded vs {layer}",
                    "entry_id": e.id, "date": e.date, "value": None, "call": None,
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
                    status, tail = DISAGREE, "they disagree, worth a second look"
                line.update(value=z, call=level, status=status, evidence=INFERENCE,
                            uncertainty="a placeholder cutoff of one standard deviation; the "
                                        "reference cohort's own spread and the sample's tumour "
                                        "content are not known here",
                            text=f"{said}; {name} z-score {z:+.2f} against {ref}: {level} (at "
                                 f"{Z_CUT:g} SD, placeholder); {tail}.")
            out.append(line)
    return out


# --------------------------------------------------------------------------- methylation

def _beta(e) -> dict | None:
    """The methylation entry's values as betas, or None when its scale is not beta or M-value."""
    vals, scale = values_of(e), scale_of(e)
    if scale == "beta":
        return vals
    if scale == "m-value":
        return {k: 1 / (1 + 2 ** -m) if m > -1000 else 0.0 for k, m in vals.items()}
    return None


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
    rvals, rref = (values_of(rna), reference(rna)) if rna else ({}, None)
    out = []
    for gene, spec in genes.items():
        line = {"gene": gene, "entry_id": e.id, "date": e.date, "beta": None,
                "methylated": None, "rna": rvals.get(gene), "status": NO_COMPARISON,
                "why": spec["why"], "source": data.cite(spec["source"]), "evidence": OBSERVED}
        if betas is None:
            line["text"] = (f"{gene}: the methylation layer is on the {scale_of(e) or 'unstated'} "
                            "scale, not beta or M-value; not read.")
            out.append(line)
            continue
        if gene not in betas:
            line["text"] = f"{gene} promoter not measured in the methylation layer."
            out.append(line)
            continue
        beta = betas[gene]
        meth = beta >= METHYLATED
        head = (f"{gene} {'methylated' if meth else 'unmethylated'} (beta {beta:.2f}; the "
                f"cutoff, a placeholder, is {METHYLATED:g})")
        r = rvals.get(gene)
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
            tail = (f"RNA z-score {r:+.2f} against {rref}: " + (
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
    vals, scale = values_of(rna), scale_of(rna)
    if scale == "tpm":
        tpm = vals
    elif scale == "log2(tpm+1)":
        tpm = {k: 2 ** v - 1 for k, v in vals.items() if k in genes and 0 <= v < 1000}
    else:
        return {**out, "why": f"defined on TPM; this RNA layer is on the {scale or 'unstated'} "
                              "scale"}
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
    return (f"{name}: {score}, {s['measured']} of {s['of']} genes measured{part}; "
            f"{s['method']}.")


def subtype_text(s: dict) -> str:
    if not s.get("call"):
        return f"{s['scheme']}: no call ({s['why']})."
    others = ", ".join(f"{k} {v:+.2f}" for k, v in s["cor"].items())
    return (f"{s['scheme']}: nearest centroid {s['call']} over {s['genes']} genes "
            f"(Spearman {others}; margin {s['margin']:.2f}"
            + (", borderline" if s.get("borderline") else "") + ").")


def findings(file: PatientFile) -> list[Finding]:
    found, out = layers(file), []
    for layer, e in found.items():
        out.append(Finding(f"omics:layer:{layer}", f"{_describe(file, e).capitalize()}.",
                           OBSERVED, "omics", (e.id,), {"features": len(values_of(e))}))
    rna = found.get("rna")
    if rna is not None:
        for name, s in set_scores(rna, sets_for(file)).items():
            out.append(Finding(f"omics:set:{name}", set_text(name, s), OBSERVED, "omics",
                               (rna.id,), {"value": s["score"], "measured": s["measured"],
                                           "of": s["of"]}))
    for x in marker_lines(file):
        detail = {"value": x["value"], "status": x["status"]}
        if x.get("uncertainty"):
            detail["uncertainty_note"] = x["uncertainty"]
        out.append(Finding(f"omics:marker:{x['marker']}:{x['layer']}", x["text"], x["evidence"],
                           "omics", (x["entry_id"],), detail))
    for x in methylation_lines(file):
        out.append(Finding(f"omics:methylation:{x['gene']}", x["text"], x["evidence"], "omics",
                           (x["entry_id"],), {"value": x["beta"], "status": x["status"],
                                              "source": x["source"]}))
    imm = immune(file)
    if imm["score"] is not None:
        out.append(Finding("omics:immune:cytolytic", imm["text"], INFERENCE, "omics",
                           (imm["entry_id"],), {"value": imm["score"],
                                                "uncertainty_note": imm["uncertainty"]}))
    for s in subtypes(file):
        if s.get("call"):
            out.append(Finding(f"omics:subtype:{s['scheme']}", subtype_text(s), INFERENCE,
                               "omics", (s["entry_id"],),
                               {"call": s["call"], "margin": s["margin"], "genes": s["genes"],
                                "uncertainty_note": "a rank correlation to each centroid; the "
                                                    "margin is the distance to the runner-up"}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    """A recorded marker that disagrees with its gene's measured level; a borderline subtype."""
    out = []
    for x in marker_lines(file):
        if x["status"] == DISAGREE:
            out.append(Alert(
                x["text"].rstrip("."), INFERENCE,
                f"recorded status against the measured z-score at {Z_CUT:g} SD of the stated "
                "reference cohort", Z_CUT_SOURCE, x["date"], "weak",
                "the cutoff is a placeholder; " + x["check"], 2, ("omics", x["entry_id"]),
                f"omics:marker:{x['marker']}:{x['layer']}:disagree"))
    for s in subtypes(file):
        if s.get("borderline"):
            e = file.entry(s["entry_id"])
            out.append(Alert(
                f"{s['scheme']} call {s['call']} beats the runner-up by only {s['margin']:.2f} "
                "in correlation: a borderline call", INFERENCE,
                "margin from the nearest centroid to the next", LOW_MARGIN_SOURCE,
                e.date if e else None, "weak", "the margin cutoff is a placeholder", 1,
                ("omics", s["entry_id"]), f"omics:subtype:{s['scheme']}:borderline"))
    return out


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
    rows = [("set score: mean z-score of the measured genes (z-scores against a stated cohort)",
             ZSCORE_SOURCE, every),
            ("set score: mean within-sample percentile rank (no reference cohort)", RANK_SOURCE,
             every),
            ("subtype: nearest centroid, on centroids a project supplies", CENTROID_SOURCE,
             "the cancers a project supplies centroids for"),
            ("subtype call borderline under a margin of 0.1", LOW_MARGIN_SOURCE, every),
            ("marker high or low at one standard deviation of the reference cohort",
             Z_CUT_SOURCE, "cancers with marker data: " + ", ".join(data.MARKERS)),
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
