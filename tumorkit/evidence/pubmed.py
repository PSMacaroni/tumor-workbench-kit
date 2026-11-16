"""PubMed: papers that match a few search words (NCBI E-utilities: esearch, then esummary).
Keeps each paper's title, journal, year and PMID, never an abstract. Without an API key NCBI
allows at most 3 requests a second, so requests here are spaced to keep under that."""

from __future__ import annotations

import re
import threading
import time
import urllib.parse

from tumorkit.evidence import Lookup, ask, cut, fetch_json, item

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ABOUT = {"name": "PubMed", "url": "https://pubmed.ncbi.nlm.nih.gov",
         "license": "NCBI/NLM terms for E-utilities; titles and journal names as PubMed lists "
                    "them, no abstracts kept",
         "sends": "search words made of a sequenced variant's gene and change and the file's "
                  "cancer name (such as BRAF V600E melanoma), to NCBI E-utilities, with the tool "
                  "name tumorkit and no email address or key"}
GAP = 0.34  # seconds between two requests: NCBI's limit is 3 a second without a key
_PMID = re.compile(r"\d{1,10}")
_YEAR = re.compile(r"\d{4}")
_lock, _last = threading.Lock(), [0.0]


def _paced(fetch):
    """``fetch`` with requests at least ``GAP`` apart across the whole process."""
    def call(url, **kw):
        with _lock:
            wait = _last[0] + GAP - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            try:
                return fetch(url, **kw)
            finally:
                _last[0] = time.monotonic()
    return call


def _entry(pmid: str, doc, fetched: str):
    if not isinstance(doc, dict):
        return None
    title = cut(doc.get("title"), 300)
    journal = cut(doc.get("source") or doc.get("fulljournalname"), 120)
    year = _YEAR.match(doc.get("pubdate") or "") if isinstance(doc.get("pubdate"), str) else None
    year = year.group() if year else ""
    if not title:
        return None
    return item(ABOUT, "pubmed", pmid, title, result=", ".join(x for x in (journal, year) if x),
                fetched=fetched, url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", title=title,
                journal=journal, year=year)


def _ids_ok(answer) -> bool:
    """A cacheable search answer: a list of ids, not empty, no error."""
    found = answer.get("esearchresult") if isinstance(answer, dict) else None
    ids = found.get("idlist") if isinstance(found, dict) else None
    return isinstance(ids, list) and bool(ids) and not answer.get("error")


def search(terms, *, limit: int = 10, fetch=fetch_json, cache=None,
           today: str | None = None) -> Lookup:
    """Up to ``limit`` papers for the search words ``terms`` (such as ["BRAF", "V600E",
    "melanoma"]), in PubMed's own order."""
    if isinstance(terms, str) or not all(isinstance(t, str) for t in terms):
        return Lookup(error="PubMed: the search words must be a list of text")
    words = " ".join(t.strip() for t in terms if t.strip())
    if not words:
        return Lookup(error="PubMed: at least one search word is needed")
    paced = _paced(fetch)
    query = {"db": "pubmed", "term": words, "retmax": max(1, min(int(limit), 100)),
             "retmode": "json", "tool": "tumorkit"}
    answer, _, error = ask(paced, cache, f"{EUTILS}/esearch.fcgi?{urllib.parse.urlencode(query)}",
                           today=today, keep=_ids_ok)
    if error:
        return Lookup(error=f"PubMed: {error}")
    if isinstance(answer, dict) and answer.get("error"):
        return Lookup(error="PubMed: the service refused the request (a rate limit?)")
    found = answer.get("esearchresult") if isinstance(answer, dict) else None
    ids = found.get("idlist") if isinstance(found, dict) else None
    if not isinstance(ids, list):
        return Lookup(error="PubMed: the search answer was not of the expected shape")
    ids = [i for i in ids if isinstance(i, str) and _PMID.fullmatch(i)]
    if not ids:
        return Lookup(notes=(f"PubMed lists no paper for {cut(words, 40)}",))
    query = {"db": "pubmed", "id": ",".join(ids), "retmode": "json", "tool": "tumorkit"}
    answer, fetched, error = ask(paced, cache,
                                 f"{EUTILS}/esummary.fcgi?{urllib.parse.urlencode(query)}",
                                 today=today, keep=lambda a: isinstance(a, dict)
                                 and isinstance(a.get("result"), dict) and not a.get("error"))
    if error:
        return Lookup(error=f"PubMed: {error}")
    docs = answer.get("result") if isinstance(answer, dict) else None
    if not isinstance(docs, dict):
        return Lookup(error="PubMed: the summary answer was not of the expected shape")
    items = [e for i in ids for e in [_entry(i, docs.get(i), fetched)] if e is not None]
    notes = ([f"{len(ids) - len(items)} papers without a title were left out"]
             if len(items) < len(ids) else [])
    return Lookup(tuple(items), tuple(notes))


run = search  # what tumorkit.evidence.collect calls
