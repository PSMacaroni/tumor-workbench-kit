"""Ensembl VEP: the predicted effect of a variant named in HGVS (rest.ensembl.org): its
consequence and impact on the MANE Select transcript (else the canonical one) and the scores VEP
returns (SIFT, PolyPhen, AlphaMissense). These are predictions by other people's models, so the
evidence workbench labels each item a model inference, with every predictor's own call and score
as its uncertainty, for clinician review. VEP has no result page per variant, so an item has no
link; the request it came from is kept in ``request``."""

from __future__ import annotations

import math
import re
import urllib.parse

from tumorkit.evidence import Lookup, ask, cut, fetch_json, item

REST = "https://rest.ensembl.org"
OPTIONS = "content-type=application/json&canonical=1&mane=1&AlphaMissense=1"
ABOUT = {"name": "Ensembl VEP", "url": "https://rest.ensembl.org",
         "license": "EMBL-EBI terms of use (free to use); cite McLaren et al., Genome Biol 2016, "
                    "doi:10.1186/s13059-016-0974-4",
         "sends": "a sequenced variant's name in HGVS protein notation (such as "
                  "BRAF:p.Val600Glu), to Ensembl's public REST API"}
SCORES = {"SIFT": ("sift_score", "sift_prediction"),
          "PolyPhen": ("polyphen_score", "polyphen_prediction")}
TIMEOUT = 60  # seconds: VEP with AlphaMissense took over 20 s on 2026-11-16
_HGVS = re.compile(r"[A-Za-z0-9._-]{1,40}:[cgmnpr]\.[A-Za-z0-9_*>+()=-]{1,60}")


def _number(x):
    """A finite number from the answer, else None."""
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return None
    try:
        return x if math.isfinite(x) else None
    except OverflowError:  # an int too large for a float
        return None


def _scores(t: dict) -> dict:
    """{name: {"score", "call"}} for each score the answer gives a finite number for."""
    out = {}
    for name, (score, call) in SCORES.items():
        if _number(t.get(score)) is not None:
            out[name] = {"score": t[score], "call": cut(t.get(call), 60)}
    am = t.get("alphamissense")
    if isinstance(am, dict) and _number(am.get("am_pathogenicity")) is not None:
        out["AlphaMissense"] = {"score": am["am_pathogenicity"],
                                "call": cut(am.get("am_class"), 60)}
    return out


def _transcript(record: dict) -> dict:
    """The MANE Select transcript's annotation, else the canonical one's, else the first."""
    found = record.get("transcript_consequences")
    tcs = [t for t in found if isinstance(t, dict)] if isinstance(found, list) else []
    return (next((t for t in tcs if t.get("mane_select")), None)
            or next((t for t in tcs if t.get("canonical")), None) or (tcs[0] if tcs else {}))


def _entry(record: dict, name: str, url: str, fetched: str):
    t = _transcript(record)
    terms = t.get("consequence_terms")
    consequence = cut(terms[0] if isinstance(terms, list) and terms else
                      record.get("most_severe_consequence"), 60)
    if not consequence:
        return None
    impact = cut(t.get("impact"), 20)
    scores = _scores(t)
    transcript = cut(t.get("transcript_id"), 30)
    if isinstance(t.get("mane_select"), str):
        transcript = f"{transcript} (MANE Select {cut(t['mane_select'], 30)})"
    said = "; ".join(f"{k} {v['score']:g}" + (f" ({v['call'].replace('_', ' ')})"
                                              if v["call"] else "")
                     for k, v in scores.items())
    statement = (f"{consequence.replace('_', ' ')}"
                 + (f" on {transcript}" if transcript else "")
                 + (f", impact {impact}" if impact else "") + (f"; {said}" if said else ""))
    return item(ABOUT, "vep", name, statement,
                result=", ".join(x for x in (consequence, impact) if x), fetched=fetched,
                level=impact, about={"gene": cut(t.get("gene_symbol"), 20)},
                consequence=consequence, impact=impact, transcript=transcript, scores=scores,
                request=url)


def effect(hgvs: str, *, fetch=fetch_json, cache=None, today: str | None = None) -> Lookup:
    """VEP's prediction for one variant named in HGVS, such as ``BRAF:p.Val600Glu``."""
    if not isinstance(hgvs, str) or not _HGVS.fullmatch(hgvs.strip()):
        return Lookup(error="Ensembl VEP: give a variant in HGVS, such as BRAF:p.Val600Glu")
    name = hgvs.strip()
    url = f"{REST}/vep/human/hgvs/{urllib.parse.quote(name, safe=':')}?{OPTIONS}"
    answer, fetched, error = ask(fetch, cache, url, today=today, timeout=TIMEOUT,
                                 keep=lambda a: isinstance(a, list) and bool(a))
    if error:
        return Lookup(error=f"Ensembl VEP: {error}")
    if isinstance(answer, dict) and answer.get("error"):
        return Lookup(error="Ensembl VEP: the service could not read the variant's name")
    if not isinstance(answer, list):
        return Lookup(error="Ensembl VEP: the answer was not of the expected shape")
    records = [r for r in answer if isinstance(r, dict)]
    record = next((r for r in records if r.get("input") == name), records[0] if records else None)
    if record is None:
        return Lookup(notes=(f"Ensembl VEP returned no effect for {cut(name, 40)}",))
    found = _entry(record, name, url, fetched)
    if found is None:
        return Lookup(notes=(f"Ensembl VEP's answer for {cut(name, 40)} gave no consequence",))
    return Lookup((found,))


run = effect  # what tumorkit.evidence.collect calls
