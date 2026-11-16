"""The evidence package: the one network call, the cache, the queries a file suggests (and what
they never send), and collect then ingest. No network: fakes stand in for every service."""

import json
import time
import urllib.error
import urllib.parse
from email.message import Message

import pytest

from tumorkit import __version__, evidence, intake
from tumorkit.evidence import BadAnswer, Cache, fetch_json, queries
from tumorkit.model import Entry, add_version, new_file

TODAY = "2026-11-16"


class Fake:
    """A stand-in for fetch_json: answers by service, counts the calls."""

    def __init__(self, error=None):
        self.error, self.calls = error, []

    def __call__(self, url, data=None, **kw):
        self.calls.append((url, data))
        if self.error is not None:
            raise self.error
        if "civicdb" in url:
            profile = data["variables"]["profile"]
            return {"data": {"evidenceItems": {"nodes": [{
                "id": len(profile), "name": f"EID{len(profile)}", "evidenceLevel": "B",
                "evidenceType": "PREDICTIVE", "significance": "SENSITIVITYRESPONSE",
                "description": f"Synthetic statement about {profile}.",
                "therapies": [{"name": "Drugname"}], "source": {"citation": "Doe 2020"}}]}}}
        if "clinicaltrials" in url:
            term = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("query.term")
            # the variant's trial is listed for the cancer too
            ncts = ["NCT00000002"] if term else ["NCT00000002", "NCT00000001"]
            return {"studies": [{"protocolSection": {
                "identificationModule": {"nctId": nct, "briefTitle": "A synthetic trial"},
                "statusModule": {"overallStatus": "RECRUITING"}}} for nct in ncts]}
        raise AssertionError(f"unexpected address {url}")


def secret_file():
    """A file whose id, title, dates, text and facts must never be sent."""
    file = new_file("P-SECRETID", "Jane Q Secretname", "melanoma", now="2026-01-01T00:00:00")
    return add_version(file, [
        Entry(kind="sequencing", name="sample SECRETSAMPLE", date="2026-02-03",
              details={"sample": "SECRETSAMPLE", "variants": [
                  {"gene": "BRAF", "change": "p.V600E", "vaf": 0.4},
                  {"gene": "BRAF", "change": "p.V600E", "vaf": 0.4},  # the same, twice
                  {"gene": "Jane Doe lives here", "change": "p.V600E"},  # not a gene symbol
                  {"gene": "TP53", "change": "see the note on 2026-02-03"}]}),  # not a change
        Entry(kind="document", name="SECRETNOTE", date="2026-02-04",
              details={"text": "Free text SECRETTEXT.", "facts": [
                  {"name": "stage", "value": "SECRETVALUE", "sentence": "SECRETSENTENCE"}]}),
    ], "synthetic", now="2026-02-05T00:00:00")


# fetch_json: the one place that touches the network


class Answer:
    def __init__(self, body: bytes):
        self.body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self, n=-1):
        return self.body[:n] if n >= 0 else self.body


def test_fetch_json_sends_the_kit_user_agent_and_json(monkeypatch):
    sent = {}

    def urlopen(request, timeout):
        sent.update(headers=dict(request.header_items()), body=request.data, timeout=timeout)
        return Answer(b'{"ok": true}')

    monkeypatch.setattr("urllib.request.urlopen", urlopen)
    assert fetch_json("https://example.org/x", data={"q": 1}) == {"ok": True}
    assert sent["headers"]["User-agent"] == f"tumorkit/{__version__}"
    assert sent["headers"]["Content-type"] == "application/json"
    assert json.loads(sent["body"]) == {"q": 1} and sent["timeout"] == 20
    assert "Cookie" not in sent["headers"]


@pytest.mark.parametrize("body", [b"<html>Are you a robot?</html>", b"\xff\xfe", b""])
def test_fetch_json_refuses_an_answer_that_is_not_json(monkeypatch, body):
    monkeypatch.setattr("urllib.request.urlopen", lambda request, timeout: Answer(body))
    with pytest.raises(BadAnswer, match="not JSON"):
        fetch_json("https://example.org/x")


def test_fetch_json_refuses_an_oversized_answer_and_plain_http(monkeypatch):
    monkeypatch.setattr("urllib.request.urlopen",
                        lambda request, timeout: Answer(b" " * (evidence.MAX_ANSWER + 1)))
    with pytest.raises(BadAnswer, match="larger"):
        fetch_json("https://example.org/x")
    with pytest.raises(ValueError, match="https"):
        fetch_json("http://example.org/x")
    with pytest.raises(ValueError, match="https"):
        fetch_json("file:///etc/passwd")


def test_reason_names_each_failure_without_quoting_the_service():
    headers = Message()
    assert "rate limited" in evidence.reason(
        urllib.error.HTTPError("u", 429, "Too Many Requests", headers, None))
    assert "HTTP 503" in evidence.reason(urllib.error.HTTPError("u", 503, "x", headers, None))
    assert "timed out" in evidence.reason(TimeoutError())
    assert "timed out" in evidence.reason(urllib.error.URLError(TimeoutError()))
    assert "could not be reached" in evidence.reason(urllib.error.URLError("no route"))
    assert "not JSON" in evidence.reason(BadAnswer("the answer is not JSON"))
    assert evidence.reason(ValueError("SECRET outside text")) == "the answer could not be read"


# the cache


def test_the_cache_keeps_an_answer_and_survives_a_broken_file(tmp_path):
    cache = Cache(tmp_path / "c")
    assert cache.get("k") is None
    cache.put("k", {"a": [1, 2]})
    assert cache.get("k") == {"a": [1, 2]}
    assert all(len(p.stem) == 32 for p in (tmp_path / "c").iterdir())  # named by a hash
    next((tmp_path / "c").iterdir()).write_text("{not json", encoding="utf-8")
    assert cache.get("k") is None
    cache.put("bad", {1, 2})  # not JSON: skipped, not an error
    assert cache.get("bad") is None


def test_ask_uses_the_cache_on_the_second_call_and_keeps_the_first_day(tmp_path):
    cache, fake = Cache(tmp_path), Fake()
    first = evidence.civic.lookup("BRAF", "V600E", fetch=fake, cache=cache, today="2026-01-01")
    again = evidence.civic.lookup("BRAF", "V600E", fetch=fake, cache=cache, today=TODAY)
    assert len(fake.calls) == 1
    assert again.items[0].details["fetched"] == first.items[0].details["fetched"] == "2026-01-01"


def test_a_refusal_in_the_answer_is_not_cached(tmp_path):
    calls = []

    def limited(url, data=None, **kw):
        calls.append(url)
        return {"error": "API rate limit exceeded"}

    for _ in range(2):
        assert evidence.ask(limited, Cache(tmp_path), "https://example.org/x")[0]
    assert len(calls) == 2


# queries: built only from derived terms


def test_queries_send_nothing_but_genes_changes_and_the_cancer():
    file = secret_file()
    sent = json.dumps([q["args"] for q in queries(file)])
    for secret in ("P-SECRETID", "Secretname", "2026-02-03", "2026-02-04", "SECRETSAMPLE",
                   "SECRETNOTE", "SECRETTEXT", "SECRETVALUE", "SECRETSENTENCE", "Jane", "note"):
        assert secret not in sent
    assert "BRAF" in sent and "melanoma" in sent and "BRAF:p.Val600Glu" in sent


def test_queries_ask_each_service_once_per_distinct_variant():
    found = queries(secret_file())
    assert [q["source"] for q in found] == ["civic", "trials", "vep", "pubmed", "trials"]
    assert found[0]["args"] == {"gene": "BRAF", "change": "p.V600E", "cancer": "melanoma"}
    assert found[-1]["args"]["terms"] == [] and found[-1]["why"] == "the file's cancer"


def test_queries_leave_out_a_cancer_name_that_is_not_a_plain_name():
    file = new_file("P-0001", "x", "melanoma; see https://example.org")
    assert queries(file) == []


def test_a_huge_hand_edited_variant_is_left_out_quickly():
    file = add_version(new_file("P-0001", "x", "melanoma"), [Entry(
        kind="sequencing", name="s", details={"variants": [
            {"gene": "B" * 200_000, "change": "p.V600E"},
            {"gene": "BRAF", "change": "p." + "V" * 200_000}]})], "x")
    started = time.monotonic()
    assert [q["source"] for q in queries(file)] == ["trials"]
    assert time.monotonic() - started < 1
    assert len(evidence.cut("word " * 200_000, 50)) == 50


def test_hgvs_names_a_substitution_only():
    assert evidence.hgvs("KRAS", "p.G12D") == "KRAS:p.Gly12Asp"
    assert evidence.hgvs("APC", "p.R1450*") == "APC:p.Arg1450Ter"
    assert evidence.hgvs("APC", "p.K103Nfs*5") is None


# collect, then ingest


def test_collect_then_ingest_adds_one_version_and_a_second_run_adds_nothing():
    file, fake = secret_file(), Fake()
    result = evidence.collect(file, fetch=fake, today=TODAY)
    assert [e.details["ref"] for e in result.entries] == ["EID10", "NCT00000002", "NCT00000001"]
    assert result.rejected == []
    assert "1 found by more than one lookup, kept once" in result.notes
    about = {e.details["ref"]: e.details["about"] for e in result.entries}
    assert about["NCT00000002"] == {"gene": "BRAF", "change": "p.V600E", "cancer": "melanoma"}
    assert about["NCT00000001"] == {"cancer": "melanoma"}
    assert about["EID10"]["drug"] == "Drugname"
    saved, duplicates = intake.ingest(file, result, "Evidence looked up")
    assert len(saved.versions) == len(file.versions) + 1 and duplicates == []
    assert all(e.date is None for e in saved.active if e.kind == "evidence")
    again = evidence.collect(saved, fetch=fake, today="2026-12-01")  # another day: still held
    assert again.entries == []
    assert {r.reason for r in again.rejected} == {intake.ALREADY}
    assert intake.ingest(saved, again, "again")[0] is saved


def test_collect_with_no_network_refuses_each_lookup_with_the_reason_and_adds_nothing():
    file = secret_file()
    result = evidence.collect(file, sources=("civic", "trials", "vep", "pubmed"),
                              fetch=Fake(urllib.error.URLError("down")))
    assert result.entries == [] and len(result.rejected) == 5
    assert all("could not be reached" in r.reason for r in result.rejected)
    assert intake.ingest(file, result, "x")[0] is file


def test_collect_refuses_an_unknown_source_and_sends_nothing_for_it():
    fake = Fake()
    result = evidence.collect(secret_file(), sources=("oncokb",), fetch=fake)
    assert fake.calls == [] and result.rejected[0].reason == "not a known source"


def test_collect_never_raises_on_a_fake_that_raises_anything():
    result = evidence.collect(secret_file(), fetch=Fake(RuntimeError("boom")))
    assert result.entries == [] and "RuntimeError" in result.rejected[0].reason
