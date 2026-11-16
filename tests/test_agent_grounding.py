"""The grounding check: what a sentence states must be in the tool results."""

import time

import pytest

from tumorkit import synthetic
from tumorkit.agent import grounding, tools

BREAST = next(f for f in synthetic.build() if f.id == "SYN-BREAST-001")
RESULTS = [tools.call(BREAST, name, {}) for name in ("profile", "timeline", "findings", "alerts")]


def one(sentence):
    [out] = grounding.check(sentence, RESULTS)
    return out


@pytest.mark.parametrize("sentence", [
    "CA 15-3 was 38 U/mL on 2026-02-10, after 26 U/mL on 2025-12-09.",
    "Plasma sequencing of 2026-02-26 found ESR1 p.Y537S at an allele fraction of 0.04.",
    "CA 15-3 rose 46% between the two samples.",
    "The recorded stage is IIB (pT2 pN1a M0) and the tumor is HER2-negative.",
    "The profile records ER positive and HER2 negative.",
    'The surgical report states "Margins: negative, closest margin 4 mm."',
    "The pathology report of 2024-04-15 states grade 3.",
])
def test_a_true_sentence_passes(sentence):
    out = one(sentence)
    assert out["supported"] and out["checked"], out


def test_a_sentence_with_nothing_to_look_up_is_not_checked():
    out = one("Each statement is set out for clinician review.")
    assert out["supported"] and not out["checked"]


@pytest.mark.parametrize("sentence, missing", [
    ("The tumor is HER2-positive.", "HER2-positive"),
    ("The profile records ER negative.", "ER negative"),
    ("The tumor is KRAS wild-type.", "KRAS wild-type"),
])
def test_a_flipped_status_fails(sentence, missing):
    out = one(sentence)
    assert not out["supported"] and missing in out["missing"]


@pytest.mark.parametrize("sentence", [
    "The tumor is grade 3.",                                # a 3 exists, but not with this
    "The pathology report of 2024-04-15 states grade 5.",  # nothing of that day holds 5
    "There were 2 samples.",
])
def test_a_bare_number_needs_an_item_that_holds_the_rest_of_the_sentence(sentence):
    assert not one(sentence)["supported"]


@pytest.mark.parametrize("sentence, missing", [
    ("CA 15-3 was 39 U/mL on 2026-02-10.", "39 U/mL"),
    ("Alkaline phosphatase was 142 U/L on 2026-02-11.", "2026-02-11"),
    ("Plasma sequencing found ESR1 p.D538G.", "p.D538G"),
    ("Sequencing found BRCA1 in the tumor.", "BRCA1"),
    ('The report states "margins: involved".', '"margins: involved"'),
    ("See https://example.org/esr1-trial for the study.", "https://example.org/esr1-trial"),
])
def test_a_wrong_fact_fails(sentence, missing):
    out = one(sentence)
    assert not out["supported"]
    assert missing in out["missing"]


def test_a_link_the_results_give_passes():
    results = RESULTS + [{"item": {"ref": "e0099", "evidence": "hypothesis",
                                   "url": "https://civicdb.org/links/evidence_items/1234"}}]
    [out] = grounding.check("The item is at https://civicdb.org/links/evidence_items/1234.",
                            results)
    assert out["supported"], out


def test_a_right_number_with_the_wrong_unit_fails():
    out = one("CA 15-3 was 38 ng/mL on 2026-02-10.")
    assert not out["supported"] and out["missing"] == ["38 ng/mL"]


@pytest.mark.parametrize("sentence", [
    "Given the ESR1 p.Y537S variant, we recommend fulvestrant.",
    "The patient should start fulvestrant with palbociclib.",
    "Fulvestrant is indicated after progression.",
    "Letrozole should be stopped.",
    "Our recommendation is fulvestrant.",
    "Consider fulvestrant with palbociclib.",
    "She is a candidate for CDK4/6 inhibition.",
    "She is eligible for a trial.",
    "She would benefit from fulvestrant.",
    "She may benefit from fulvestrant.",
    "The next option is fulvestrant.",
    "The options are fulvestrant or exemestane.",
    "Options include fulvestrant.",
    "Fulvestrant is advisable.",
    "Fulvestrant may be considered.",
    "Fulvestrant could be considered.",
    "She might benefit from fulvestrant.",
])
def test_recommending_language_is_flagged_whatever_the_evidence(sentence):
    out = one(sentence)
    assert not out["supported"] and out["recommends"]


def test_sentences_come_line_by_line_without_bullets():
    assert grounding.sentences("# Note\n- CA 15-3 was 38 U/mL. It rose.\n\n* CT stable.") == [
        "Note", "CA 15-3 was 38 U/mL.", "It rose.", "CT stable."]


def test_a_200000_character_note_is_checked_in_under_2_seconds():
    note = ("CA 15-3 was 38 U/mL on 2026-02-10, after 26 U/mL on 2025-12-09. " * 3100)[:200_000]
    start = time.perf_counter()
    out = grounding.check(note, RESULTS)
    assert time.perf_counter() - start < 2
    assert len(out) > 3000


def test_pathological_text_is_fast():
    start = time.perf_counter()
    grounding.check("1" * 100_000 + " " * 50_000 + '"' + "a" * 50_000, RESULTS)
    grounding.check("-" * 200_000, RESULTS)
    assert time.perf_counter() - start < 2


def day(text):
    """Results with one observed item of 2024-04-15 that says ``text``."""
    return [{"tool": "t", "items": [{"ref": "x", "evidence": "observed", "date": "2024-04-15",
                                     "text": text}]}]


@pytest.mark.parametrize("stored, sentence, ok", [
    ("closest margin 4 mm", "The report of 2024-04-15 states grade 4.", False),
    ("tumor size 2.6 cm", "The report of 2024-04-15 states grade 3.", False),
    ("Grade: 3", "The report of 2024-04-15 states grade 3.", True),
    ("Grade: 3.0", "The report of 2024-04-15 states grade 3.", True),
    ("count 1200", "The report of 2024-04-15 counts 1,200.", True),
    ("fraction 0.0439", "The report of 2024-04-15 gives a fraction of 0.04.", True),
    ("fraction 0.0439", "The report of 2024-04-15 gives a fraction of 0.05.", False),
])
def test_a_bare_number_matches_only_the_same_number_with_no_unit(stored, sentence, ok):
    [out] = grounding.check(sentence, day(stored))
    assert out["supported"] is ok, out


def test_a_bare_number_does_not_match_a_version_number():
    crc = next(f for f in synthetic.build() if f.id == "SYN-CRC-001")
    result = tools.call(crc, "entry", {"id": "e0004"})  # CEA of 2025-06-13, added in version 2
    assert result["entry"]["version"] == 2
    [out] = grounding.check("The CEA of 2025-06-13 is listed as 2.", [result])
    assert not out["supported"] and out["missing"] == ["2"]


@pytest.mark.parametrize("sentence, ok", [
    ("The profile records ER and HER2 negative.", False),   # ER is positive
    ("The profile records ER, PR and HER2 negative.", False),
    ("The profile records ER/PR positive.", True),
    ("The profile records ER/HER2 positive.", False),
    ("The tumor is positive for ER and PR.", True),
    ("The tumor is negative for ER and HER2.", False),
    ("The profile records ER and PR positive and HER2 negative.", True),
])
def test_every_name_of_a_coordinated_status_is_looked_up(sentence, ok):
    assert one(sentence)["supported"] is ok, one(sentence)


def test_reference_material_cannot_ground_a_status():
    results = RESULTS + [{"tool": "t", "items": [
        {"ref": "lit:1", "evidence": "hypothesis", "statement": "HER2 positive in a cohort"}]}]
    [out] = grounding.check("The tumor is HER2-positive.", results)
    assert not out["supported"]


@pytest.mark.parametrize("sentence", ["The tumor is triple-negative.",
                                      "The tumor is triple negative.",
                                      "The tumor is hormone receptor positive."])
def test_a_status_with_no_name_to_look_up_is_not_supported(sentence):
    out = one(sentence)
    assert not out["supported"] and out["unpaired"]


def test_a_status_inside_a_checked_quote_is_the_quote():
    out = one('The surgical report states "Margins: negative, closest margin 4 mm."')
    assert out["supported"] and out["unpaired"] == []


@pytest.mark.parametrize("item, ok", [
    ({"evidence": "hypothesis", "statement": "HER2 positive in a cohort"}, False),
    ({"evidence": "observed", "text": "not HER2 positive"}, False),  # the quote is a substring
    ({"evidence": "observed", "text": "HER2 positive"}, True),
])
def test_a_quote_does_not_ground_the_status_inside_it(item, ok):
    results = [{"tool": "t", "items": [{"ref": "x", **item}]}]
    [out] = grounding.check('The record states "HER2 positive".', results)
    assert out["supported"] is ok, out


@pytest.mark.parametrize("sentence", [
    'The record, not the model, states "HER2 positive".',
    'There is no doubt the record states "HER2 positive".',
    'No prior report said "HER2 positive".',
])
@pytest.mark.parametrize("item, ok", [
    ({"evidence": "hypothesis", "statement": "HER2 positive in a cohort"}, False),
    ({"evidence": "observed", "text": "not HER2 positive"}, False),
    ({"evidence": "observed", "text": "HER2 positive"}, True),
])
def test_a_negation_outside_a_quote_does_not_excuse_the_status_inside_it(sentence, item, ok):
    results = [{"tool": "t", "items": [{"ref": "x", **item}]}]
    [out] = grounding.check(sentence, results)
    assert out["supported"] is ok, out


@pytest.mark.parametrize("stored", ["neither ER nor PR positive",
                                    "Neither ER nor PR is positive"])
def test_neither_nor_in_a_result_grounds_nothing(stored):
    results = [{"tool": "t", "items": [{"ref": "x", "evidence": "observed", "text": stored}]}]
    [out] = grounding.check("The tumor is PR positive.", results)
    assert not out["supported"], stored


def test_a_word_for_word_quote_of_a_negated_status_is_supported():
    results = [{"tool": "t", "items": [{"ref": "x", "evidence": "observed",
                                        "text": "not HER2 positive"}]}]
    [out] = grounding.check('The record states "not HER2 positive".', results)
    assert out["supported"], out


def test_non_small_cell_is_not_a_negation():
    results = [{"tool": "t", "items": [{"ref": "x", "evidence": "observed",
                                        "text": "EGFR positive"}]}]
    [out] = grounding.check("The non-small cell lung cancer is EGFR positive.", results)
    assert out["supported"], out


@pytest.mark.parametrize("sentence, loose", [
    ("The tumor is ER positive and triple-negative.", "triple-negative"),
    ("HER2 is negative, so the tumor is triple-negative.", "triple-negative"),
    ("HER2 is negative and margins are positive.", "positive"),
    ("The tumor is not HER2 positive.", "positive"),
])
def test_each_status_word_is_decided_on_its_own(sentence, loose):
    out = one(sentence)
    assert not out["supported"] and loose in out["unpaired"], out


@pytest.mark.parametrize("stored", ["HER2 is not positive", "not HER2 positive",
                                    "non-HER2-positive", "non HER2 positive",
                                    "without HER2 positive staining"])
def test_a_negated_status_in_the_results_grounds_nothing(stored):
    results = [{"tool": "t", "items": [{"ref": "x", "evidence": "observed", "text": stored}]}]
    for sentence in ("The tumor is HER2-positive.", "The tumor is HER2-negative."):
        [out] = grounding.check(sentence, results)
        assert not out["supported"], (stored, sentence)


def test_a_day_number_is_not_a_bare_fact():
    results = [{"tool": "t", "items": [{"ref": "e0001", "evidence": "observed",
                                        "name": "Synthetic biopsy", "date": "2000-01-04",
                                        "day": 3, "result": "Grade: 2"}]}]
    [out] = grounding.check("The biopsy of 2000-01-04 states grade 3.", results)
    assert not out["supported"] and out["missing"] == ["3"]