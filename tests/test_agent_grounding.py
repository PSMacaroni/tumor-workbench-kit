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
