"""CIViC: curated clinical evidence for a variant in a cancer (civicdb.org, public GraphQL API,
CC0). Each accepted evidence item keeps its level, type, significance, the drugs it names and its
citation. For clinician review: an item is what a curated paper reported, never advice."""

from __future__ import annotations

import re

from tumorkit.evidence import Lookup, ask, cut, fetch_json, item

API = "https://civicdb.org/api/graphql"
ABOUT = {"name": "CIViC", "url": "https://civicdb.org",
         "license": "CC0 1.0 (public domain); cite the evidence item",
         "sends": "a sequenced variant's gene and protein change (such as BRAF V600E) and the "
                  "file's cancer name (such as melanoma), to CIViC's public GraphQL API"}
LEVELS = {"A": "validated association", "B": "clinical evidence", "C": "case study",
          "D": "preclinical", "E": "inferential"}
WORDS = {"SENSITIVITYRESPONSE": "sensitivity/response", "NA": "not applicable"}
QUERY = """query($profile: String, $disease: String, $first: Int) {
  evidenceItems(molecularProfileName: $profile, diseaseName: $disease, status: ACCEPTED,
                first: $first) {
    nodes { id name evidenceLevel evidenceType significance evidenceDirection description
      disease { name } therapies { name } molecularProfile { name }
      source { citation citationId sourceType } } } }"""
_EID = re.compile(r"EID(\d{1,9})")


def _word(value) -> str:
    """A CIViC enum in words: SENSITIVITYRESPONSE -> sensitivity/response."""
    return WORDS.get(value, value.replace("_", " ").lower()) if isinstance(value, str) else ""


def _name(node, key: str) -> str:
    sub = node.get(key)
    return cut(sub.get("name"), 120) if isinstance(sub, dict) else ""


def _entry(node: dict, gene: str, change: str, cancer: str, fetched: str):
    """One evidence item as an entry, or None when it has no usable id."""
    m = _EID.fullmatch(node.get("name") or "") if isinstance(node.get("name"), str) else None
    number = m.group(1) if m else (str(node["id"]) if isinstance(node.get("id"), int)
                                   and not isinstance(node.get("id"), bool) else "")
    if not number:
        return None
    ref = f"EID{number}"
    level = node.get("evidenceLevel") if node.get("evidenceLevel") in LEVELS else ""
    kind, significance = _word(node.get("evidenceType")), _word(node.get("significance"))
    therapies = node.get("therapies") if isinstance(node.get("therapies"), list) else []
    drugs = cut(", ".join(t["name"] for t in therapies
                          if isinstance(t, dict) and isinstance(t.get("name"), str)), 200)
    source = node.get("source") if isinstance(node.get("source"), dict) else {}
    citation = cut(source.get("citation"), 160)
    pmid = source.get("citationId")
    if source.get("sourceType") == "PUBMED" and isinstance(pmid, str) and pmid.isdigit():
        citation = f"{citation}, PMID {pmid}".lstrip(", ")
    statement = (cut(node.get("description"), 600)
                 or f"CIViC {kind or 'evidence'} item: {significance or 'no significance given'}")
    parts = [f"level {level}" if level else "", kind, significance, drugs]
    return item(ABOUT, "civic", ref, statement, result=", ".join(p for p in parts if p),
                fetched=fetched, url=f"https://civicdb.org/evidence/{number}", level=level,
                on={"gene": gene, "change": change, "cancer": cancer, "drug": drugs},
                type=kind, significance=significance,
                direction=_word(node.get("evidenceDirection")), disease=_name(node, "disease"),
                profile=_name(node, "molecularProfile"), citation=citation)


def lookup(gene: str, change: str = "", cancer: str = "", *, fetch=fetch_json, cache=None,
           limit: int = 20, today: str | None = None) -> Lookup:
    """Accepted CIViC evidence items whose molecular profile names ``gene`` and ``change``
    ("V600E"; empty: any profile of the gene) in diseases whose name contains ``cancer``, in
    CIViC's own order."""
    if not all(isinstance(x, str) for x in (gene, change, cancer)):
        return Lookup(error="CIViC: the gene, change and cancer must be text")
    profile = " ".join(p for p in (gene.strip(), change.strip().removeprefix("p.")) if p)
    if not profile:
        return Lookup(error="CIViC: a gene is needed")
    variables = {"profile": profile, "disease": cancer.strip() or None,
                 "first": max(1, min(int(limit), 100))}
    answer, fetched, error = ask(fetch, cache, API, {"query": QUERY, "variables": variables},
                                 today)
    if error:
        return Lookup(error=f"CIViC: {error}")
    what = f"{profile}{' in ' + cancer if cancer else ''}"
    if isinstance(answer, dict) and answer.get("errors"):
        return Lookup(error="CIViC: the service refused the query")
    data = answer.get("data") if isinstance(answer, dict) else None
    found = data.get("evidenceItems") if isinstance(data, dict) else None
    nodes = found.get("nodes") if isinstance(found, dict) else None
    if not isinstance(nodes, list):
        return Lookup(error="CIViC: the answer was not of the expected shape")
    items = [e for n in nodes if isinstance(n, dict)
             for e in [_entry(n, gene, change, cancer, fetched)] if e is not None]
    notes = [f"CIViC holds no accepted evidence item for {cut(what, 40)}"] if not nodes else []
    if len(items) < len(nodes):
        notes.append(f"{len(nodes) - len(items)} items of an unexpected shape were left out")
    return Lookup(tuple(items), tuple(notes))


run = lookup  # what tumorkit.evidence.collect calls
