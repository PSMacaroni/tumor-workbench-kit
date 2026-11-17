"""The evidence package: the one network call, the cache, the queries a file suggests (and what
they never send), and collect then ingest. No network: fakes stand in for every service, and
``fetch_json``'s opener is replaced in its own tests."""

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from email.message import Message

import pytest

from tumorkit import __version__, evidence, intake
from tumorkit.evidence import BadAnswer, Cache, fetch_json, queries
from tumorkit.model import Entry, add_version, new_file

TODAY = "2026-11-16"
CIVIC_NODE = {"evidenceLevel": "B", "evidenceType": "PREDICTIVE",
              "significance": "SENSITIVITYRESPONSE", "therapies": [{"name": "Drugname"}],
              "source": {"citation": "Doe 2020"}}


class Fake:
    """A stand-in for fetch_json for all four services: answers by address, records every
    call (address, body and any other argument)."""

    def __init__(self, error=None):
        self.error, self.calls = error, []

    def __call__(self, url, data=None, **kw):
        self.calls.append((url, data, kw))
        if self.error is not None:
            raise self.error
        if "civicdb" in url:
            profile = data["variables"]["profile"]
            return {"data": {"evidenceItems": {"nodes": [{
                **CIVIC_NODE, "id": len(profile), "name": f"EID{len(profile)}",
                "description": f"Synthetic statement about {profile}.",
                "molecularProfile": {"name": profile}}]}}}
        if url == evidence.trials.VERSION:
            return {"apiVersion": "2.0.5", "dataTimestamp": "2026-11-13T10:00:06"}
        if "clinicaltrials" in url:
            term = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("query.term")
            # the variant's trial is listed for the cancer too
            ncts = ["NCT00000002"] if term else ["NCT00000002", "NCT00000001"]
            return {"studies": [{"protocolSection": {
                "identificationModule": {"nctId": nct, "briefTitle": "A synthetic trial"},
                "statusModule": {"overallStatus": "RECRUITING"}}} for nct in ncts]}
        if "ensembl" in url:
            return [{"input": "BRAF:p.Val600Glu", "most_severe_consequence": "missense_variant",
                     "transcript_consequences": [{"impact": "MODERATE", "sift_score": 0.02,
                                                  "sift_prediction": "deleterious"}]}]
        if "esearch" in url:
            return {"esearchresult": {"idlist": ["1"]}}
        if "esummary" in url:
            return {"result": {"1": {"title": "A synthetic paper.", "pubdate": "2020"}}}
        raise AssertionError(f"unexpected address {url}")


def secret_file():
    """A file whose id, title, dates, text, facts and timestamps must never be sent."""
    file = new_file("P-SECRETID", "Jane Q Secretname", "melanoma",
                    now="2011-11-11T11:11:11+00:00")
    return add_version(file, [
        Entry(kind="sequencing", name="sample SECRETSAMPLE", date="2012-02-03",
              details={"sample": "SECRETSAMPLE", "variants": [
                  {"gene": "BRAF", "change": "p.V600E", "vaf": 0.4},
                  {"gene": "BRAF", "change": "p.V600E", "vaf": 0.4},  # the same, twice
                  {"gene": "Jane Doe lives here", "change": "p.V600E"},  # not a gene symbol
                  {"gene": "Smith", "change": "p.V600E"},  # a surname
                  {"gene": "P-SECRETID", "change": "p.V600E"},  # an id
                  {"gene": "20120203", "change": "p.V600E"},  # a date
                  {"gene": "TP53", "change": "Smith"},
                  {"gene": "TP53", "change": "2012-02-03"},
                  {"gene": "TP53", "change": "P-SECRETID"},
                  {"gene": "TP53", "change": "see the note on 2012-02-03"}]}),
        Entry(kind="document", name="SECRETNOTE", date="2012-02-04",
              details={"text": "Free text SECRETTEXT.", "facts": [
                  {"name": "stage", "value": "SECRETVALUE", "sentence": "SECRETSENTENCE"}]}),
    ], "synthetic", now="2013-03-13T13:13:13+00:00")


SECRETS = ("P-SECRETID", "SECRETID", "Secretname", "Jane", "Smith", "2012", "2011", "2013",
           "11:11", "13:13", "SECRETSAMPLE", "SECRETNOTE", "SECRETTEXT", "SECRETVALUE",
           "SECRETSENTENCE", "note")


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


class Opener:
    def __init__(self, body: bytes):
        self.body, self.sent = body, {}

    def open(self, request, timeout):
        self.sent.update(headers=dict(request.header_items()), body=request.data,
                         timeout=timeout, url=request.full_url)
        return Answer(self.body)


def test_fetch_json_sends_the_kit_user_agent_and_json(monkeypatch):
    opener = Opener(b'{"ok": true}')
    monkeypatch.setattr(evidence, "_opener", opener)
    assert fetch_json("https://example.org/x", data={"q": 1}) == {"ok": True}
    sent = opener.sent
    assert sent["headers"]["User-agent"] == f"tumorkit/{__version__}"
    assert sent["headers"]["Content-type"] == "application/json"
    assert json.loads(sent["body"]) == {"q": 1} and sent["timeout"] == 20
    assert "Cookie" not in sent["headers"]


def test_the_real_opener_keeps_no_cookies_and_follows_https_only():
    handlers = [type(h) for h in evidence._opener.handlers]
    assert urllib.request.HTTPCookieProcessor not in handlers
    assert evidence._HttpsOnly in handlers
    request = urllib.request.Request("https://example.org/x")
    rule = evidence._HttpsOnly()
    for target in ("http://example.org/x", "ftp://example.org/x", "file:///etc/passwd"):
        with pytest.raises(BadAnswer, match="not https"):
            rule.redirect_request(request, None, 302, "Found", Message(), target)
    assert rule.redirect_request(request, None, 302, "Found", Message(),
                                 "https://example.org/y").full_url == "https://example.org/y"


@pytest.mark.parametrize("body", [b"<html>Are you a robot?</html>", b"\xff\xfe", b""])
def test_fetch_json_refuses_an_answer_that_is_not_json(monkeypatch, body):
    monkeypatch.setattr(evidence, "_opener", Opener(body))
    with pytest.raises(BadAnswer, match="not JSON"):
        fetch_json("https://example.org/x")


def test_fetch_json_refuses_an_oversized_answer_and_plain_http(monkeypatch):
    monkeypatch.setattr(evidence, "_opener", Opener(b" " * (evidence.MAX_ANSWER + 1)))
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
    assert Cache(tmp_path / "c", refresh=True).get("k") is None  # "look up again"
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
    evidence.civic.lookup("BRAF", "V600E", fetch=fake, cache=Cache(tmp_path, refresh=True))
    assert len(fake.calls) == 2  # look up again: past the cache


@pytest.mark.parametrize("answer", [{"error": "API rate limit exceeded"}, {"studies": "x"},
                                    {"studies": []}, []])
def test_a_refusal_a_wrong_shape_or_an_empty_answer_is_not_cached(tmp_path, answer):
    calls = []

    def fetch(url, data=None, **kw):
        calls.append(url)
        return answer

    for _ in range(2):
        evidence.trials.search("melanoma", fetch=fetch, cache=Cache(tmp_path))
    assert len(calls) == 2 and not list(tmp_path.iterdir())


# queries: built only from derived terms


def one_variant(gene: str, change: str):
    """A file with one variant and a cancer name that is not sent (so only the variant can be)."""
    return add_version(new_file("P-0001", "x", "x1"), [Entry(
        kind="sequencing", name="s", details={"variants": [{"gene": gene, "change": change}]})],
        "x")


@pytest.mark.parametrize("gene", ["BRAF", "TP53", "HLA-A", "NKX2-1", "C9orf72", "C11orf65",
                                  "ERBB2", "CDKN2A", "KMT2D", "H3-3A", "HLA-DRB1", "TMEM132D"])
def test_real_gene_symbols_pass(gene):
    assert evidence.variants(one_variant(gene, "p.V600E")) == [(gene, "p.V600E")]


@pytest.mark.parametrize("gene", ["Smith", "SMITH JONES", "20260203", "2026-02-03", "P-SECRETID",
                                  "P-0001", "braf", "B", "BRAF;", "A" * 30, "MRN-123456",
                                  "ID12345678", "SSN123456789", "a@b.org", "C:\\x", "BRAF\nX"])
def test_text_not_shaped_like_a_gene_symbol_is_not_a_gene(gene):
    assert evidence.variants(one_variant(gene, "p.V600E")) == []


@pytest.mark.parametrize("gene", ["SMITH", "PT-0001", "NOV2026"])
def test_an_upper_case_word_shaped_like_a_gene_symbol_passes_the_shape_check(gene):
    """A shape check, not a name check: the page's Sends column is the last guard."""
    assert evidence.variants(one_variant(gene, "p.V600E")) == [(gene, "p.V600E")]


REAL_CHANGES = ["p.H1047R", "p.E746_A750del", "p.K103Nfs*5", "p.Y537S", "p.V600E", "p.G12D",
                "p.E545K", "p.R273H", "p.T790M", "p.L858R", "p.E746_A750delinsQ", "V600E",
                "p.Val600Glu", "p.R213*", "p.R1450*", "c.1234+1G>A", "c.35G>A", "c.5266dupC",
                "c.1799T>A", "c.-14G>A", "g.140753336A>T", "p.K103Nfs*?", "p.Lys103AsnfsTer?",
                "c.123456G>A", "n.12C>T", "g.123456789del"]


@pytest.mark.parametrize("change", REAL_CHANGES)
def test_real_hgvs_changes_pass(change):
    assert evidence.variants(one_variant("BRAF", change)) == [("BRAF", change)]


# Refused although real (docs/evidence.md says so, and the page lists them as not sent): a start
# loss with an unknown consequence, a stop-codon extension, a bare frameshift with no stop, the
# legacy stop written X, exon-level text, a fusion, a copy-number word.
REFUSED_REAL = ["p.M1?", "p.*342Qext*5", "p.K103fs", "p.R213X", "exon 19 deletion", "fusion",
                "amplification"]
BAD_CHANGES = ["Smith", "20260203", "2026-02-03", "P-SECRETID", "p.Smith", "see note", "c.",
               "p.V", "", "Nov2026", "Jan032026", "Dec16", "Mar16th", "Nov16_2026", "M1234567",
               "S123456789", "E12345678901", "P0001", "D20260203", "K1A0B1",
               "c.1-800-555-0199", "g.2026-02-03", "n.555-1234", "c.20260203", "Jun2026=x",
               "A1" + "bcdfghjklmnopqrstuvwxyzbcdfghj", "a@b.org", "https://x.org/a",
               # a position never starts with 0
               "P0001A", "P0001=", "P0001del", "A000001A", "c.0G>A", "p.V0E", "g.0del",
               # a c. or n. position has at most 6 digits
               "c.19800101C>T", "c.20260203A>G", "c.20260203=", "c.1800555-0199G>A",
               "n.1234567del", "c.1234567+1G>A"]


def test_spaces_around_a_gene_or_a_change_are_stripped_and_the_stripped_value_is_sent():
    file = one_variant("  BRAF ", "\tp.V600E \n")
    assert evidence.variants(file) == [("BRAF", "p.V600E")]
    fake = Fake()
    evidence.collect(file, sources=("civic",), fetch=fake)
    assert fake.calls[0][1]["variables"]["profile"] == "BRAF V600E"


def test_the_variants_left_out_are_listed_for_the_page_cut_to_40_characters():
    file = add_version(one_variant("BRAF", "p.V600E"), [Entry(
        kind="sequencing", name="t", details={"variants": [
            {"gene": "EGFR", "change": "exon 19 deletion"}, {"gene": "BRAF", "change": "p.V600E"},
            {"gene": "EML4-ALK", "change": "fusion " + "x" * 100}]})], "y")
    assert evidence.left_out(file)[0] == "EGFR exon 19 deletion"
    assert len(evidence.left_out(file)) == 2 and len(evidence.left_out(file)[1]) == 40
    assert evidence.variants(file) == [("BRAF", "p.V600E")]


@pytest.mark.parametrize("change", BAD_CHANGES + REFUSED_REAL)
def test_a_date_an_id_a_postcode_or_a_phone_number_is_not_a_change_and_is_not_sent(change):
    fake = Fake()
    result = evidence.collect(one_variant("BRAF", change), sources=tuple(evidence.SOURCES),
                              fetch=fake)
    assert evidence.variants(one_variant("BRAF", change)) == []
    assert fake.calls == [] and result.entries == []


def test_queries_send_nothing_but_genes_changes_and_the_cancer():
    file = secret_file()
    sent = json.dumps([q["args"] for q in queries(file)])
    for secret in SECRETS:
        assert secret not in sent, secret
    assert "BRAF" in sent and "melanoma" in sent and "BRAF:p.Val600Glu" in sent


def test_collect_with_all_four_sources_sends_nothing_from_the_file_but_derived_terms(tmp_path):
    """End to end: every address, body and argument each service would be sent."""
    fake = Fake()
    result = evidence.collect(secret_file(), sources=tuple(evidence.SOURCES), fetch=fake,
                              cache=Cache(tmp_path))
    assert result.entries and not [r for r in result.rejected if r.reason != intake.ALREADY]
    assert {urllib.parse.urlparse(u).netloc for u, _, _ in fake.calls} == {
        "civicdb.org", "clinicaltrials.gov", "rest.ensembl.org", "eutils.ncbi.nlm.nih.gov"}
    sent = urllib.parse.unquote_plus(json.dumps([[u, d, k] for u, d, k in fake.calls]))
    for secret in SECRETS:
        assert secret not in sent, secret


def test_queries_ask_each_service_once_per_distinct_variant():
    found = queries(secret_file())
    assert [q["source"] for q in found] == ["civic", "trials", "vep", "pubmed", "trials"]
    assert found[0]["args"] == {"gene": "BRAF", "change": "p.V600E", "cancer": "melanoma"}
    assert found[-1]["args"]["terms"] == [] and found[-1]["why"] == "the file's cancer"


def test_a_site_is_sent_to_the_registry_as_a_cancer_and_the_page_args_say_so():
    file = add_version(new_file("P-0001", "x", "breast"), [Entry(
        kind="sequencing", name="s", details={"variants": [{"gene": "PIK3CA",
                                                            "change": "p.H1047R"}]})], "x")
    trial_args = [q["args"] for q in queries(file) if q["source"] == "trials"]
    assert {a["cancer"] for a in trial_args} == {"breast cancer"}
    civic_args = next(q["args"] for q in queries(file) if q["source"] == "civic")
    assert civic_args["cancer"] == "breast"


def test_queries_leave_out_a_cancer_name_that_is_not_a_plain_name():
    file = new_file("P-0001", "x", "melanoma; see https://example.org")
    assert queries(file) == []


def test_a_huge_hand_edited_variant_is_left_out_quickly():
    file = add_version(new_file("P-0001", "x", "melanoma"), [Entry(
        kind="sequencing", name="s", details={"variants": [
            {"gene": "B" * 200_000, "change": "p.V600E"},
            {"gene": "BRAF", "change": "p." + "V" * 200_000},
            {"gene": "BRAF", "change": "p.V" + "1" * 200_000}]})], "x")
    started = time.monotonic()
    assert [q["source"] for q in queries(file)] == ["trials"]
    assert time.monotonic() - started < 1
    assert len(evidence.cut("word " * 200_000, 50)) == 50


def test_hgvs_names_a_substitution_only():
    assert evidence.hgvs("KRAS", "p.G12D") == "KRAS:p.Gly12Asp"
    assert evidence.hgvs("APC", "p.R1450*") == "APC:p.Arg1450Ter"
    assert evidence.hgvs("APC", "p.K103Nfs*5") is None
    assert evidence.hgvs("X", "p.A1B") is None and evidence.hgvs("X", "p.X1A") is None  # no such
    # amino acid: None, never a KeyError


# collect, then ingest


def test_collect_then_ingest_adds_one_version_and_a_second_run_adds_nothing():
    file, fake = secret_file(), Fake()
    result = evidence.collect(file, fetch=fake, today=TODAY)
    assert [e.details["ref"] for e in result.entries] == ["EID10", "NCT00000002", "NCT00000001"]
    assert result.rejected == []
    assert "1 found by more than one lookup, kept once" in result.notes
    assert "CIViC: 1 asked, 1 answered, 0 failed, 1 items found" in result.notes
    assert "ClinicalTrials.gov: 2 asked, 2 answered, 0 failed, 3 items found" in result.notes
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


def test_a_withdrawn_item_is_not_offered_again():
    file, fake = secret_file(), Fake()
    saved, _ = intake.ingest(file, evidence.collect(file, fetch=fake), "Evidence looked up")
    civic_id = next(e.id for e in saved.active if e.details.get("source") == "civic")
    gone = add_version(saved, withdraw=[civic_id], event="withdrawn")
    again = evidence.collect(gone, fetch=fake)
    assert again.entries == []
    assert [r.reason for r in again.rejected if r.what == "CIViC EID10"] == [evidence.WITHDRAWN]


def test_collect_with_no_network_refuses_each_lookup_with_the_reason_and_adds_nothing():
    file = secret_file()
    result = evidence.collect(file, sources=("civic", "trials", "vep", "pubmed"),
                              fetch=Fake(urllib.error.URLError("down")))
    assert result.entries == [] and len(result.rejected) == 5
    assert all("could not be reached" in r.reason for r in result.rejected)
    assert result.notes[-1] == evidence.NONE_ANSWERED
    assert intake.ingest(file, result, "x")[0] is file


def test_one_service_failing_and_one_answering_empty_is_said_per_service():
    def fetch(url, data=None, **kw):
        if "civicdb" in url:
            raise TimeoutError
        return {"studies": []}

    result = evidence.collect(secret_file(), fetch=fetch)
    assert evidence.NONE_ANSWERED not in result.notes
    assert "CIViC: 1 asked, 0 answered, 1 failed, 0 items found" in result.notes
    assert "ClinicalTrials.gov: 2 asked, 2 answered, 0 failed, 0 items found" in result.notes


def test_collect_stops_starting_lookups_when_the_time_is_used_up():
    def slow(url, data=None, **kw):
        time.sleep(0.05)
        return Fake()(url, data, **kw)

    result = evidence.collect(secret_file(), sources=tuple(evidence.SOURCES), fetch=slow,
                              budget=0.01)
    later = [r for r in result.rejected if r.reason == evidence.NOT_THIS_TIME]
    assert len(result.entries) == 1 and len(later) == 4
    assert any("not looked up this time" in n for n in result.notes)
    none = evidence.collect(secret_file(), fetch=slow, budget=0)
    assert none.entries == [] and len(none.rejected) == 3


def test_collect_refuses_an_unknown_source_and_sends_nothing_for_it():
    fake = Fake()
    result = evidence.collect(secret_file(), sources=("oncokb",), fetch=fake)
    assert fake.calls == [] and result.rejected[0].reason == "not a known source"


def test_collect_never_raises_on_a_fake_that_raises_anything():
    result = evidence.collect(secret_file(), fetch=Fake(RuntimeError("boom")))
    assert result.entries == [] and "RuntimeError" in result.rejected[0].reason


def test_a_connector_that_raises_inside_collect_is_a_refusal(monkeypatch):
    def broken(*args, **kw):
        raise KeyError("a bug")

    monkeypatch.setattr(evidence.civic, "run", broken)
    result = evidence.collect(secret_file(), fetch=Fake())
    (refusal,) = [r for r in result.rejected if r.what.startswith("CIViC")]
    assert refusal.reason == "CIViC: the lookup failed (KeyError)"
    assert [e.details["source"] for e in result.entries] == ["trials", "trials"]
