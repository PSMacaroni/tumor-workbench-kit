"""CIViC connector: a fake answer of the real GraphQL shape (as civicdb.org answered for BRAF
V600E in melanoma on 2026-11-16, cut down), every failure as an error or a note, never an
exception. No network."""

import copy
import urllib.error
from email.message import Message

import pytest

from tumorkit.evidence import BadAnswer, Cache, civic

TODAY = "2026-11-16"
NODE = {
    "id": 1409, "name": "EID1409", "evidenceLevel": "A", "evidenceType": "PREDICTIVE",
    "significance": "SENSITIVITYRESPONSE", "evidenceDirection": "SUPPORTS",
    "description": "Phase 3 randomized clinical trial comparing vemurafenib with dacarbazine.",
    "disease": {"name": "Skin Melanoma"}, "therapies": [{"name": "Vemurafenib"}],
    "molecularProfile": {"name": "BRAF V600E"},
    "source": {"citation": "Chapman et al., 2011", "citationId": "21639808",
               "sourceType": "PUBMED"}}
ANSWER = {"data": {"evidenceItems": {"nodes": [NODE, {
    **NODE, "id": 95, "name": "EID95", "evidenceLevel": "B", "description": "",
    "therapies": [{"name": "Dabrafenib"}, {"name": "Trametinib"}], "source": None}]}}}


def fake(answer):
    def fetch(url, data=None, **kw):
        fetch.calls.append((url, data))
        if isinstance(answer, BaseException):
            raise answer
        return copy.deepcopy(answer)
    fetch.calls = []
    return fetch


def test_a_real_shaped_answer_gives_items_with_level_type_significance_drugs_and_citation():
    fetch = fake(ANSWER)
    found = civic.lookup("BRAF", "p.V600E", "melanoma", fetch=fetch, today=TODAY)
    assert found.error == "" and found.notes == ()
    first, second = found.items
    d = first.details
    assert (d["source"], d["ref"], d["level"]) == ("civic", "EID1409", "A")
    assert d["type"] == "predictive" and d["significance"] == "sensitivity/response"
    assert d["about"] == {"gene": "BRAF", "change": "p.V600E", "cancer": "melanoma",
                          "drug": "Vemurafenib"}
    assert d["citation"] == "Chapman et al., 2011, PMID 21639808"
    assert (d["profile"], d["match"], d["disease"]) == ("BRAF V600E", "this variant",
                                                        "Skin Melanoma")
    assert d["url"] == "https://civicdb.org/evidence/1409"
    assert d["fetched"] == TODAY and d["license"].startswith("CC0")
    assert first.kind == "evidence" and first.date is None and first.workbench == "evidence"
    assert second.details["about"]["drug"] == "Dabrafenib, Trametinib"
    assert second.details["statement"]  # no description: a statement is still given
    url, body = fetch.calls[0]
    assert url == civic.API
    assert body["variables"] == {"profile": "BRAF V600E", "disease": "melanoma", "first": 20}


def test_a_gene_alone_asks_for_any_profile_of_the_gene():
    fetch = fake(ANSWER)
    civic.lookup("BRAF", fetch=fetch, limit=500)
    assert fetch.calls[0][1]["variables"] == {"profile": "BRAF", "disease": None, "first": 100}


@pytest.mark.parametrize("error, says", [
    (urllib.error.URLError("no route"), "could not be reached"),
    (TimeoutError(), "timed out"),
    (urllib.error.HTTPError(civic.API, 429, "Too Many", Message(), None), "rate limited"),
    (BadAnswer("the answer is not JSON (an error page or a bot check)"), "not JSON"),
])
def test_a_failed_request_comes_back_as_an_error(error, says):
    found = civic.lookup("BRAF", "V600E", fetch=fake(error))
    assert found.items == () and says in found.error and found.error.startswith("CIViC:")


@pytest.mark.parametrize("answer", [
    {"errors": [{"message": "Field 'x' doesn't exist"}]}, {"data": None}, [], "text",
    {"data": {"evidenceItems": {"nodes": "x"}}}])
def test_a_malformed_answer_comes_back_as_an_error(answer):
    found = civic.lookup("BRAF", "V600E", fetch=fake(answer))
    assert found.items == () and found.error


def test_an_empty_answer_is_a_note_not_an_error():
    found = civic.lookup("BRAF", "V600E", "melanoma",
                         fetch=fake({"data": {"evidenceItems": {"nodes": []}}}))
    assert found.items == () and found.error == ""
    assert found.notes == ("CIViC holds no accepted evidence item for BRAF V600E in melanoma",)


def test_odd_items_are_left_out_with_a_note_and_odd_fields_do_not_crash():
    nodes = [NODE, "x", {"name": "EID<script>", "id": "7"}, {
        "id": 3, "evidenceLevel": "Z", "evidenceType": 5, "therapies": "Vemurafenib",
        "disease": "Melanoma", "source": {"citationId": 12}}]
    found = civic.lookup("BRAF", "V600E", fetch=fake({"data": {"evidenceItems": {"nodes": nodes}}}))
    assert [e.details["ref"] for e in found.items] == ["EID1409", "EID3"]
    odd = found.items[1].details
    assert odd["level"] == "" and odd["about"] == {"gene": "BRAF", "change": "V600E"}
    assert found.notes == ("2 items of an unexpected shape were left out",)


@pytest.mark.parametrize("level", [["A"], {"A": 1}, 5, None, "AB"])
def test_a_level_that_is_not_one_letter_of_text_does_not_raise(level):
    found = civic.lookup("BRAF", "V600E", fetch=fake(
        {"data": {"evidenceItems": {"nodes": [{**NODE, "evidenceLevel": level}]}}}))
    assert found.error == "" and found.items[0].details["level"] == ""


@pytest.mark.parametrize("profile, says", [
    ("BRAF V600E", "this variant"), ("braf v600e", "this variant"),
    ("BRAF V600E AND BRAF Amplification", "compound profile"),
    ("(BRAF V600E OR BRAF V600K) AND NOT NRAS Q61K", "compound profile"),
    ("BRAF V600E/K", "another profile"), ("BRAF V600", "another profile"),
    ("", "profile not given")])
def test_each_item_says_how_its_profile_relates_to_the_variant_asked_for(profile, says):
    node = {**NODE, "molecularProfile": {"name": profile}}
    found = civic.lookup("BRAF", "p.V600E", "melanoma",
                         fetch=fake({"data": {"evidenceItems": {"nodes": [node]}}}))
    assert found.items[0].details["match"] == says
    assert found.items[0].details["profile"] == profile


def test_a_gene_alone_marks_every_item_a_profile_of_the_gene():
    found = civic.lookup("BRAF", fetch=fake(ANSWER))
    assert {e.details["match"] for e in found.items} == {"a profile of the gene"}


def test_over_long_outside_text_is_cut():
    long = {**NODE, "description": "word " * 1000, "therapies": [{"name": "x" * 500}]}
    found = civic.lookup("BRAF", "V600E",
                         fetch=fake({"data": {"evidenceItems": {"nodes": [long]}}}))
    d = found.items[0].details
    assert len(d["statement"]) <= 600 and d["statement"].endswith("…")
    assert len(d["about"]["drug"]) <= 200


def test_the_cache_is_used_on_the_second_call(tmp_path):
    fetch, cache = fake(ANSWER), Cache(tmp_path)
    first = civic.lookup("BRAF", "V600E", fetch=fetch, cache=cache)
    second = civic.lookup("BRAF", "V600E", fetch=fetch, cache=cache)
    assert len(fetch.calls) == 1 and first == second


def test_bad_arguments_are_an_error_not_an_exception():
    assert civic.lookup("", fetch=fake(ANSWER)).error == "CIViC: a gene is needed"
    assert "text" in civic.lookup(None, fetch=fake(ANSWER)).error
