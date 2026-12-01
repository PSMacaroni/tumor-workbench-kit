"""Ensembl VEP connector: a fake answer of the real REST shape (as rest.ensembl.org answered for
BRAF:p.Val600Glu on 2026-11-16, cut down), every failure as an error or a note. No network."""

import copy
import urllib.error
from email.message import Message

import pytest

from tumorkit.evidence import BadAnswer, Cache, vep

TODAY = "2026-11-16"
OTHER = {"transcript_id": "ENST00000288602", "impact": "MODERATE", "gene_symbol": "BRAF",
         "consequence_terms": ["missense_variant"], "sift_score": 0,
         "sift_prediction": "deleterious_low_confidence", "polyphen_score": 0.43,
         "polyphen_prediction": "benign"}
MANE = {"transcript_id": "ENST00000646891", "mane_select": "NM_004333.6", "canonical": 1,
        "impact": "MODERATE", "gene_symbol": "BRAF", "consequence_terms": ["missense_variant"],
        "sift_score": 0, "sift_prediction": "deleterious_low_confidence",
        "polyphen_score": 0.935, "polyphen_prediction": "probably_damaging",
        "alphamissense": {"am_class": "likely_pathogenic", "am_pathogenicity": 0.9927}}
ANSWER = [{"input": "BRAF:p.Val600Glu", "most_severe_consequence": "missense_variant",
           "assembly_name": "GRCh38", "transcript_consequences": [OTHER, MANE],
           "colocated_variants": [{"id": "CM112509", "allele_string": "HGMD_MUTATION"}]}]


def fake(answer):
    def fetch(url, data=None, **kw):
        fetch.calls.append((url, kw))
        if isinstance(answer, BaseException):
            raise answer
        return copy.deepcopy(answer)
    fetch.calls = []
    return fetch


def test_a_real_shaped_answer_gives_the_mane_transcripts_effect_and_scores():
    fetch = fake(ANSWER)
    found = vep.effect("BRAF:p.Val600Glu", fetch=fetch, today=TODAY)
    assert found.error == "" and found.notes == ()
    (e,) = found.items
    d = e.details
    assert (d["source"], d["ref"], d["level"]) == ("vep", "BRAF:p.Val600Glu", "MODERATE")
    assert d["consequence"] == "missense_variant" and d["impact"] == "MODERATE"
    assert d["transcript"] == "ENST00000646891 (MANE Select NM_004333.6)"
    assert d["scores"] == {
        "SIFT": {"score": 0, "call": "deleterious_low_confidence"},
        "PolyPhen": {"score": 0.935, "call": "probably_damaging"},
        "AlphaMissense": {"score": 0.9927, "call": "likely_pathogenic"}}
    assert "AlphaMissense 0.9927 (likely pathogenic)" in d["statement"]
    assert "HGMD" not in str(d) and "CM112509" not in str(d)  # co-located records not read
    assert d["about"] == {"gene": "BRAF"} and d["fetched"] == TODAY and "McLaren" in d["license"]
    url, kw = fetch.calls[0]
    assert url == (f"{vep.REST}/vep/human/hgvs/BRAF:p.Val600Glu?{vep.OPTIONS}")
    assert kw == {"timeout": vep.TIMEOUT}
    assert d["url"] == "" and d["request"] == url  # no page a person can open per variant


def test_without_mane_the_canonical_transcript_then_the_first_is_read():
    answer = copy.deepcopy(ANSWER)
    answer[0]["transcript_consequences"] = [OTHER, {**MANE, "mane_select": None}]
    assert vep.effect("BRAF:p.Val600Glu", fetch=fake(answer)).items[0].details[
        "transcript"] == "ENST00000646891"
    answer[0]["transcript_consequences"] = [OTHER]
    assert vep.effect("BRAF:p.Val600Glu", fetch=fake(answer)).items[0].details[
        "transcript"] == "ENST00000288602"


@pytest.mark.parametrize("name", ["BRAF V600E", "", "BRAF:p.Val600Glu; rm -rf", None,
                                  "x" * 300 + ":p.Val600Glu"])
def test_a_name_that_is_not_hgvs_is_refused_before_anything_is_sent(name):
    fetch = fake(ANSWER)
    found = vep.effect(name, fetch=fetch)
    assert "HGVS" in found.error and fetch.calls == []


@pytest.mark.parametrize("error, says", [
    (urllib.error.URLError("no route"), "could not be reached"),
    (TimeoutError(), "timed out"),
    (urllib.error.HTTPError(vep.REST, 429, "Too Many", Message(), None), "rate limited"),
    (urllib.error.HTTPError(vep.REST, 400, "Bad", Message(), None), "HTTP 400"),
    (BadAnswer("the answer is not JSON (an error page or a bot check)"), "not JSON"),
])
def test_a_failed_request_comes_back_as_an_error(error, says):
    found = vep.effect("BRAF:p.Val600Glu", fetch=fake(error))
    assert found.items == () and says in found.error


@pytest.mark.parametrize("answer, says", [
    ({"error": "No variant found"}, "could not read"), ({}, "expected shape"),
    ("text", "expected shape")])
def test_a_malformed_answer_comes_back_as_an_error(answer, says):
    found = vep.effect("BRAF:p.Val600Glu", fetch=fake(answer))
    assert found.items == () and says in found.error


def test_an_empty_answer_or_one_without_a_consequence_is_a_note():
    found = vep.effect("BRAF:p.Val600Glu", fetch=fake([]))
    assert found.items == () and found.error == "" and "no effect" in found.notes[0]
    found = vep.effect("BRAF:p.Val600Glu", fetch=fake([{"transcript_consequences": "x"}]))
    assert found.items == () and "no consequence" in found.notes[0]


def test_odd_scores_are_left_out_and_long_text_is_cut():
    odd = {**MANE, "sift_score": float("nan"), "polyphen_score": 10 ** 400,  # too large a float
           "alphamissense": {"am_pathogenicity": True}, "impact": "M" * 500,
           "consequence_terms": ["x" * 500]}
    d = vep.effect("BRAF:p.Val600Glu",
                   fetch=fake([{"transcript_consequences": [odd]}])).items[0].details
    assert d["scores"] == {} and len(d["impact"]) <= 20 and len(d["consequence"]) <= 60


def test_the_cache_is_used_on_the_second_call(tmp_path):
    fetch, cache = fake(ANSWER), Cache(tmp_path)
    first = vep.effect("BRAF:p.Val600Glu", fetch=fetch, cache=cache)
    second = vep.effect("BRAF:p.Val600Glu", fetch=fetch, cache=cache)
    assert len(fetch.calls) == 1 and first == second
