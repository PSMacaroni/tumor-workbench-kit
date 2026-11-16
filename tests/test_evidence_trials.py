"""ClinicalTrials.gov connector: a fake answer of the real API v2 shape (as the registry answered
for melanoma and BRAF V600E on 2026-11-16, cut down), every failure as an error or a note. A
listed trial is never said to fit a patient. No network."""

import copy
import json
import urllib.error
import urllib.parse
from email.message import Message

import pytest

from tumorkit.evidence import BadAnswer, Cache, trials

TODAY = "2026-11-16"
STUDY = {"protocolSection": {
    "identificationModule": {"nctId": "NCT06887088",
                             "briefTitle": "Encorafenib and binimetinib followed by cemiplimab"},
    "statusModule": {"overallStatus": "RECRUITING"},
    "conditionsModule": {"conditions": ["Melanoma BRAF V600E/K Mutated", "Brain Metastases"]},
    "designModule": {"phases": ["PHASE2"]},
    "armsInterventionsModule": {"interventions": [{"name": "Encorafenib + Binimetinib"},
                                                  {"name": "cemiplimab+fianlimab"}]},
    "eligibilityModule": {"eligibilityCriteria": "Inclusion Criteria:\n\n* Written consent"}}}
ANSWER = {"studies": [STUDY], "nextPageToken": "abc"}
STAMP = {"apiVersion": "2.0.5", "dataTimestamp": "2026-11-13T10:00:06"}  # /api/v2/version


def fake(answer, stamp=STAMP):
    def fetch(url, data=None, **kw):
        fetch.calls.append(url)
        if url == trials.VERSION:
            if isinstance(stamp, BaseException):
                raise stamp
            return copy.deepcopy(stamp)
        if isinstance(answer, BaseException):
            raise answer
        return copy.deepcopy(answer)
    fetch.calls = []
    return fetch


def sent(fetch) -> dict:
    return dict(urllib.parse.parse_qsl(urllib.parse.urlparse(fetch.calls[0]).query))


def test_a_real_shaped_answer_gives_the_trial_with_its_fields():
    fetch = fake(ANSWER)
    found = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, today=TODAY)
    assert found.error == "" and found.notes == ()
    (e,) = found.items
    d = e.details
    assert (d["source"], d["ref"]) == ("trials", "NCT06887088")
    assert d["title"] == d["statement"] == "Encorafenib and binimetinib followed by cemiplimab"
    assert d["phase"] == "phase 2" and d["status"] == "recruiting"
    assert d["conditions"] == ["Melanoma BRAF V600E/K Mutated", "Brain Metastases"]
    assert d["interventions"] == ["Encorafenib + Binimetinib", "cemiplimab+fianlimab"]
    assert d["eligibility"] == "Inclusion Criteria: * Written consent"
    assert d["url"] == "https://clinicaltrials.gov/study/NCT06887088"
    assert d["about"] == {"cancer": "melanoma"} and d["fetched"] == TODAY
    assert d["data_timestamp"] == "2026-11-13T10:00:06"
    assert fetch.calls[1] == trials.VERSION
    assert e.result == "phase 2, recruiting" and e.date is None
    assert "eligib" not in (e.name + e.result).lower()  # it never says a patient is eligible
    assert sent(fetch) == {"query.cond": "melanoma", "query.term": "BRAF V600E",
                           "filter.overallStatus": "RECRUITING", "pageSize": "10",
                           "fields": trials.FIELDS, "format": "json"}


@pytest.mark.parametrize("name, expected", [
    ("breast", "breast cancer"), ("lung", "lung cancer"), ("colorectal", "colorectal cancer"),
    ("melanoma", "melanoma"), ("breast cancer", "breast cancer"), ("glioblastoma", "glioblastoma"),
    ("acute myeloid leukemia", "acute myeloid leukemia"), ("hepatocellular carcinoma",
                                                           "hepatocellular carcinoma"),
    ("wilms tumor", "wilms tumor"), ("diffuse large b-cell lymphoma",
                                     "diffuse large b-cell lymphoma")])
def test_a_site_is_sent_as_a_cancer_and_a_tumor_type_as_it_is(name, expected):
    fetch = fake(ANSWER)
    trials.search(name, fetch=fetch)
    assert trials.condition(name) == expected and sent(fetch)["query.cond"] == expected


def test_the_date_of_the_registrys_data_missing_is_a_note_not_an_error():
    found = trials.search("melanoma", fetch=fake(ANSWER, stamp=TimeoutError()))
    assert found.error == "" and found.items[0].details["data_timestamp"] == ""
    assert found.notes == ("the date of the registry's data could not be read",)


def test_the_cancer_alone_sends_no_term_and_statuses_are_joined():
    fetch = fake(ANSWER)
    trials.search("melanoma", status=("RECRUITING", "NOT_YET_RECRUITING"), limit=0, fetch=fetch)
    asked = sent(fetch)
    assert "query.term" not in asked and asked["pageSize"] == "1"
    assert asked["filter.overallStatus"] == "RECRUITING,NOT_YET_RECRUITING"


@pytest.mark.parametrize("error, says", [
    (urllib.error.URLError("no route"), "could not be reached"),
    (TimeoutError(), "timed out"),
    (urllib.error.HTTPError(trials.API, 429, "Too Many", Message(), None), "rate limited"),
    (urllib.error.HTTPError(trials.API, 400, "Bad", Message(), None), "HTTP 400"),
    (BadAnswer("the answer is not JSON (an error page or a bot check)"), "not JSON"),
])
def test_a_failed_request_comes_back_as_an_error(error, says):
    found = trials.search("melanoma", fetch=fake(error))
    assert found.items == () and says in found.error


@pytest.mark.parametrize("answer", [{}, {"studies": None}, [], "text"])
def test_a_malformed_answer_comes_back_as_an_error(answer):
    found = trials.search("melanoma", fetch=fake(answer))
    assert found.items == () and "expected shape" in found.error


def test_an_empty_answer_is_a_note_not_an_error():
    found = trials.search("melanoma", ["BRAF V600E"], fetch=fake({"studies": []}))
    assert found.items == () and found.error == ""
    assert found.notes == ("no trial of the statuses asked for lists melanoma BRAF V600E",)


def test_odd_studies_are_left_out_with_a_note():
    odd = [STUDY, "x", {"protocolSection": "x"},
           {"protocolSection": {"identificationModule": {"nctId": "NCT1; DROP"}}},
           {"protocolSection": {"identificationModule": {"nctId": "NCT00000001"},
                                "designModule": {"phases": "PHASE1"},
                                "armsInterventionsModule": {"interventions": "a drug"},
                                "conditionsModule": {"conditions": [5, None]}}}]
    found = trials.search("melanoma", fetch=fake({"studies": odd}))
    assert [e.details["ref"] for e in found.items] == ["NCT06887088", "NCT00000001"]
    bare = found.items[1].details
    assert bare["phase"] == "phase not stated" and bare["interventions"] == []
    assert bare["conditions"] == [] and bare["statement"] == "Registered trial NCT00000001"
    assert found.notes == ("3 studies of an unexpected shape were left out",)


def test_over_long_outside_text_is_cut():
    study = copy.deepcopy(STUDY)
    section = study["protocolSection"]
    section["identificationModule"]["briefTitle"] = "t" * 2000
    section["eligibilityModule"]["eligibilityCriteria"] = "criterion " * 5000
    section["conditionsModule"]["conditions"] = ["c" * 500] * 50
    d = trials.search("melanoma", fetch=fake({"studies": [study]})).items[0].details
    assert len(d["title"]) <= 300 and len(d["eligibility"]) <= trials.ELIGIBILITY
    assert len(d["conditions"]) == 10 and all(len(c) <= 120 for c in d["conditions"])
    assert len(json.dumps(d)) < 5000


def test_the_cache_is_used_on_the_second_call(tmp_path):
    fetch, cache = fake(ANSWER), Cache(tmp_path)
    first = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)
    second = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)
    assert len(fetch.calls) == 2 and first == second  # the studies and the data's date


@pytest.mark.parametrize("args", [{"cancer": ""}, {"cancer": None}, {"terms": "BRAF V600E"},
                                  {"status": "RECRUITING"}, {"status": ("recruiting; x",)}])
def test_bad_arguments_are_an_error_not_an_exception(args):
    fetch = fake(ANSWER)
    found = trials.search(**{"cancer": "melanoma", **args}, fetch=fetch)
    assert found.error and fetch.calls == []


def test_each_search_keeps_the_date_of_the_registrys_data_it_was_fetched_with(tmp_path):
    stamps = iter(["2026-01-01T00:00:00", "2026-12-01T00:00:00"])

    def fetch(url, data=None, **kw):
        if url == trials.VERSION:
            return {"dataTimestamp": next(stamps)}
        return copy.deepcopy(ANSWER)

    def stamp(found):
        return found.items[0].details["data_timestamp"]

    cache = Cache(tmp_path)
    first = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)
    later = trials.search("melanoma", ["NRAS Q61K"], fetch=fetch, cache=cache)
    again = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)  # cached
    assert stamp(first) == "2026-01-01T00:00:00" and stamp(later) == "2026-12-01T00:00:00"
    assert stamp(again) == stamp(first)


def test_a_cache_entry_written_before_the_date_was_kept_with_the_search_is_a_miss(tmp_path):
    cache, fetch = Cache(tmp_path), fake(ANSWER)
    trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)
    search_url = fetch.calls[0]
    cache.put(search_url, {"fetched": "2026-01-01", "answer": copy.deepcopy(ANSWER)})  # old form
    found = trials.search("melanoma", ["BRAF V600E"], fetch=fetch, cache=cache)
    assert found.error == "" and found.items[0].details["ref"] == "NCT06887088"
    assert len(fetch.calls) == 4  # asked again, not read as "not of the expected shape"
    assert found.items[0].details["data_timestamp"] == "2026-11-13T10:00:06"
