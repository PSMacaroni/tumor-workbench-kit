"""PubMed connector: fake esearch and esummary answers of the real E-utilities shape (as NCBI
answered for BRAF V600E melanoma on 2026-11-16, cut down), every failure as an error or a note,
requests spaced for NCBI's limit. No network."""

import copy
import time
import urllib.error
import urllib.parse
from email.message import Message

import pytest

from tumorkit.evidence import BadAnswer, Cache, pubmed

TODAY = "2026-11-16"
SEARCH = {"header": {"type": "esearch"},
          "esearchresult": {"count": "2460", "idlist": ["42993853", "42969502"]}}
SUMMARY = {"header": {"type": "esummary"}, "result": {
    "uids": ["42993853", "42969502"],
    "42993853": {"uid": "42993853", "pubdate": "2026 Nov 6", "source": "Sci Adv",
                 "title": "Age reshapes selection on melanoma driver mutations.",
                 "fulljournalname": "Science advances"},
    "42969502": {"uid": "42969502", "pubdate": "2026 Oct 29", "source": "Melanoma Res",
                 "title": "Impact of bone metastases on outcomes in metastatic melanoma."}}}


@pytest.fixture(autouse=True)
def no_pause(request, monkeypatch):
    """No pause between fake requests, except in the test of the pause."""
    if "spaced" not in request.node.name:
        monkeypatch.setattr(pubmed, "GAP", 0)


def fake(search=SEARCH, summary=SUMMARY):
    def fetch(url, data=None, **kw):
        fetch.calls.append((url, time.monotonic()))
        answer = search if "esearch" in url else summary
        if isinstance(answer, BaseException):
            raise answer
        return copy.deepcopy(answer)
    fetch.calls = []
    return fetch


def query(url: str) -> dict:
    return dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))


def test_a_real_shaped_answer_gives_papers_with_title_journal_year_and_pmid():
    fetch = fake()
    found = pubmed.search(["BRAF", "V600E", "melanoma"], fetch=fetch, today=TODAY)
    assert found.error == "" and found.notes == ()
    first, second = found.items
    d = first.details
    assert (d["source"], d["ref"]) == ("pubmed", "42993853")
    assert d["title"] == d["statement"] == "Age reshapes selection on melanoma driver mutations."
    assert (d["journal"], d["year"]) == ("Sci Adv", "2026")
    assert d["url"] == "https://pubmed.ncbi.nlm.nih.gov/42993853/" and d["fetched"] == TODAY
    assert first.result == "Sci Adv, 2026" and second.details["ref"] == "42969502"
    (search_url, _), (summary_url, _) = fetch.calls
    assert query(search_url) == {"db": "pubmed", "term": "BRAF V600E melanoma", "retmax": "10",
                                 "retmode": "json", "tool": "tumorkit"}
    assert query(summary_url)["id"] == "42993853,42969502"
    assert "email" not in search_url + summary_url and "api_key" not in search_url


def test_requests_are_spaced_for_ncbis_limit_of_three_a_second():
    fetch = fake()
    pubmed.search(["BRAF"], fetch=fetch)
    pubmed.search(["KRAS"], fetch=fetch)
    times = [t for _, t in fetch.calls]
    assert len(times) == 4
    assert all(b - a >= pubmed.GAP * 0.95 for a, b in zip(times, times[1:], strict=False))


@pytest.mark.parametrize("error, says", [
    (urllib.error.URLError("no route"), "could not be reached"),
    (TimeoutError(), "timed out"),
    (urllib.error.HTTPError(pubmed.EUTILS, 429, "Too Many", Message(), None), "rate limited"),
    (BadAnswer("the answer is not JSON (an error page or a bot check)"), "not JSON"),
])
@pytest.mark.parametrize("step", ["search", "summary"])
def test_a_failed_request_comes_back_as_an_error(error, says, step):
    fetch = fake(**{step: error})
    found = pubmed.search(["BRAF"], fetch=fetch)
    assert found.items == () and says in found.error


def test_a_rate_limit_answer_in_json_is_an_error():
    found = pubmed.search(["BRAF"], fetch=fake(search={"error": "API rate limit exceeded"}))
    assert found.items == () and "rate limit" in found.error


@pytest.mark.parametrize("search, summary", [
    ({}, SUMMARY), ({"esearchresult": {"idlist": "1"}}, SUMMARY), ([], SUMMARY),
    (SEARCH, {}), (SEARCH, {"result": []}), (SEARCH, "text")])
def test_a_malformed_answer_comes_back_as_an_error(search, summary):
    found = pubmed.search(["BRAF"], fetch=fake(search, summary))
    assert found.items == () and "expected shape" in found.error


def test_an_empty_answer_is_a_note_and_asks_for_no_summary():
    fetch = fake(search={"esearchresult": {"idlist": []}})
    found = pubmed.search(["BRAF", "V600E"], fetch=fetch)
    assert found.items == () and found.error == "" and len(fetch.calls) == 1
    assert found.notes == ("PubMed lists no paper for BRAF V600E",)


def test_odd_ids_and_papers_are_left_out_with_a_note():
    search = {"esearchresult": {"idlist": ["42993853", "1; DROP", 7, "42969502", "11"]}}
    summary = copy.deepcopy(SUMMARY)
    summary["result"]["42969502"]["title"] = None
    summary["result"]["42993853"]["pubdate"] = 2026
    found = pubmed.search(["BRAF"], fetch=fake(search, summary))
    assert [e.details["ref"] for e in found.items] == ["42993853"]
    assert found.items[0].details["year"] == ""
    assert found.notes == ("2 papers without a title were left out",)


def test_over_long_outside_text_is_cut():
    summary = copy.deepcopy(SUMMARY)
    summary["result"]["42993853"]["title"] = "word " * 1000
    summary["result"]["42993853"]["source"] = "j" * 900
    d = pubmed.search(["BRAF"], fetch=fake(summary=summary)).items[0].details
    assert len(d["title"]) <= 300 and len(d["journal"]) <= 120


def test_the_cache_is_used_on_the_second_call(tmp_path):
    fetch, cache = fake(), Cache(tmp_path)
    first = pubmed.search(["BRAF"], fetch=fetch, cache=cache)
    second = pubmed.search(["BRAF"], fetch=fetch, cache=cache)
    assert len(fetch.calls) == 2 and first == second


@pytest.mark.parametrize("terms", ["BRAF", [], ["", " "], [None]])
def test_bad_terms_are_an_error_not_an_exception(terms):
    fetch = fake()
    assert pubmed.search(terms, fetch=fetch).error and fetch.calls == []
