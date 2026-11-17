"""The report rules one by one: the phrasings each must read and the ones it must not (negated,
hedged, another receptor in the same sentence), the offsets every fact carries, and speed.
Every text here is written by hand and plainly synthetic."""

import time
from pathlib import Path

import pytest

from tumorkit.intake import facts

EXAMPLES = Path(__file__).resolve().parents[1] / "tumorkit" / "examples" / "breast"


def named(text, cancer="breast") -> dict:
    """{name: value} of the facts read; a name read twice keeps every value, in a list."""
    out: dict = {}
    for f in facts.find(text, cancer):
        out.setdefault(f["name"], []).append(f["value"])
    return {k: v[0] if len(v) == 1 else v for k, v in out.items()}


@pytest.mark.parametrize("text, name, value", [
    # general
    ("Tumor size: 1.8 x 1.2 x 0.9 cm.", "Tumor size", "1.8 cm"),
    ("Greatest dimension of invasive component: 14 mm.", "Tumor size", "14 mm"),
    ("Nottingham grade 2.", "Grade", "2"),
    ("Histologic grade: III/III.", "Grade", "3"),
    ("Adenocarcinoma, poorly differentiated.", "Grade", "3"),
    ("pT2 pN1a.", "pT", "pT2"),
    ("ypT1c.", "pT", "ypT1c"),
    ("pT2N1a.", "pN", "pN1a"),
    ("pNO (OCR).", "pN", "pN0"),
    ("AJCC stage IIIB.", "Stage", "Stage IIIB"),
    ("TNM stage IIA.", "Stage", "Stage IIA"),
    ("Margins: negative.", "Margins", "negative"),
    ("Margins are not involved.", "Margins", "negative"),
    ("Closest margin: anterior, 4 mm.", "Closest margin", "4 mm"),
    ("Tumor is 2 mm from the closest deep margin.", "Closest margin", "2 mm"),
    ("Lymph nodes examined: 22.", "Lymph nodes examined", "22"),
    ("Number of positive lymph nodes: 3.", "Lymph nodes positive", "3"),
    ("2/14 lymph nodes.", "Lymph nodes examined", "14"),
    ("Lymph nodes: 1 of 3 positive.", "Lymph nodes positive", "1"),
    ("Sentinel lymph node, left axilla (0/2).", "Lymph nodes examined", "2"),
    ("Lymphovascular invasion: present.", "Lymphovascular invasion", "present"),
    ("Angiolymphatic invasion: not identified.", "Lymphovascular invasion", "absent"),
    ("No lymphovascular invasion.", "Lymphovascular invasion", "absent"),
    ("Laterality: right.", "Laterality", "right"),
    ("ECOG performance status: 1.", "ECOG performance status", "1"),
    # breast
    ("Invasive lobular carcinoma.", "Histologic type", "invasive lobular carcinoma"),
    ("Infiltrating duct carcinoma.", "Histologic type", "invasive ductal carcinoma"),
    ("Nottingham score: 7/9.", "Nottingham score", "7"),
    ("Tubules 3, nuclei 2, mitoses 1.", "Nuclear pleomorphism score", "2"),
    ("ER positive (90%).", "ER", "positive"),
    ("Estrogen receptor status: negative.", "ER", "negative"),
    ("ER+.", "ER", "positive"),
    ("ER/PR positive.", "ER", "positive"),
    ("ER and PR are negative.", "PR", "negative"),
    ("Tumor cells are positive for ER and PR.", "ER", "positive"),
    ("Tumor cells are positive for ER and PR.", "PR", "positive"),
    ("Estrogen receptor: positive (95%, Allred 8).", "ER Allred score", "8"),
    ("Progesterone receptor: positive (60%).", "PR %", "60%"),
    ("Hormone receptor status: positive.", "Hormone receptors", "positive"),
    ("HER2: negative (IHC 1+).", "HER2", "negative"),
    ("HER2: negative (IHC 1+).", "HER2 IHC", "1+"),
    ("HER2 IHC: zero or 1+.", "HER2 IHC", "0 or 1+"),
    ("HER2 by FISH: not amplified, HER2/CEP17 ratio 1.3.", "HER2 ISH", "not amplified"),
    ("HER2 by FISH: amplified, ratio 4.1.", "HER2/CEP17 ratio", "4.1"),
    ("HER2: equivocal (IHC 2+).", "HER2", "equivocal"),
    ("HER2: equivocal (IHC 2+).", "HER2 IHC", "2+"),
    ("Ki-67: 15%.", "Ki-67", "15%"),
    ("Ki-67 (MIB-1): 20%.", "Ki-67", "20%"),
    ("Ki-67 index: low.", "Ki-67", "low"),
    ("Specimen: left breast, lumpectomy.", "Specimen", "lumpectomy"),
    ("Specimen: left breast, lumpectomy.", "Laterality", "left"),
])
def test_each_rule_reads_its_phrasing(text, name, value):
    got = named(text)
    assert got.get(name) == value, got


@pytest.mark.parametrize("text, name", [
    ("Grade 3 neutropenia after cycle 2.", "Grade"),
    ("Grade: 2.", "Grade"),                                    # no system named
    ("Margins involved by invasive carcinoma: none.", "Margins"),
    ("T Stage: 2.", "Stage"),
    ("Tumor size: 6,500 mm.", "Tumor size"),                   # a number read two ways
    ("Tumor size: 2.3.4 cm.", "Tumor size"),
    ("ECOG 0-1.", "ECOG performance status"),                  # a range, not a status
    ("ER negative, PR positive (40%).", "ER %"),                # another receptor's percentage
    ("ER 95%.", "ER"),                                         # a % is never a status
    ("HER2 IHC 3+.", "HER2"),                                  # a score is never a status
    ("Positive is defined as ER staining in 1% or more of cells.", "ER"),
    ("ER positive is defined as 1% or more.", "ER"),
    ("Ki-67 <1%.", "Ki-67"),
    ("Ki-67 1-10%.", "Ki-67"),
    # a HER2 scoring legend is not a result
    ("HER2 interpretation: Negative 0-1+, Equivocal 2+, Positive 3+.", "HER2 IHC"),
    ("HER2 score 2 are considered borderline.", "HER2"),
    # a status word its own IHC score argues against
    ("HER2/NEU: positive, zero or 1+", "HER2"),
    ("HER2 weakly positive (2+).", "HER2"),
    ("HER2: negative (3+).", "HER2"),
    # negated and hedged
    ("No evidence that margins are positive.", "Margins"),
    ("Tumor size possibly 2 cm.", "Tumor size"),
    ("ER positive?", "ER"),
    ("HER2 positive is not seen.", "HER2"),
    ("Margins x(no residual tumor) positive.", "Margins"),       # a negation behind a "("
])
def test_each_rule_does_not_read_what_it_must_not(text, name):
    assert name not in named(text), named(text)


def test_another_receptor_in_the_same_sentence_keeps_its_own_value():
    got = named("ER positive (95%), PR negative (0%), HER2 negative (IHC 1+), Ki-67 30%.")
    assert got == {"ER": "positive", "ER %": "95%", "PR": "negative", "PR %": "0%",
                   "HER2": "negative", "HER2 IHC": "1+", "Ki-67": "30%"}


def test_breast_rules_read_only_for_breast_and_the_cancer_is_matched_in_any_case():
    text = "ER positive. Tumor size: 2 cm. Invasive lobular carcinoma."
    assert named(text, "colorectal") == {"Tumor size": "2 cm"} == named(text, None)
    assert named(text, " Breast ") == named(text, "breast")


def test_set_aside_says_why_each_match_was_not_kept():
    text = "Tumor size possibly 2 cm. No evidence that margins are positive. ER positive."
    found, aside = facts.read(text, "breast")
    assert [(f["name"], f["value"]) for f in found] == [("ER", "positive")]
    assert aside == [
        {"name": "Tumor size", "value": "2 cm", "sentence": "Tumor size possibly 2 cm.",
         "why": "hedged"},
        {"name": "Margins", "value": "positive",
         "sentence": "No evidence that margins are positive.", "why": "negated"}]
    assert facts.set_aside(text, "breast") == aside and facts.find(text, "breast") == found
    assert facts.set_aside("", "breast") == [] and facts.find(None) == []


def test_every_fact_carries_its_field_rule_and_the_offsets_of_its_sentence():
    text = "SURGICAL  PATHOLOGY\n\nTumor   size:\t2.6 cm.  Margins: negative; pT2 pN1a."
    found = facts.find(text, "breast")
    assert [list(f)[:3] for f in found] == [["name", "value", "sentence"]] * len(found)
    for f in found:
        assert " ".join(text[f["start"]:f["end"]].split()) == f["sentence"]
        assert f["rule"].startswith(("general/", "breast/")) and f["field"]
    assert {f["field"] for f in found} == {"size", "margins", "pT", "pN"}


@pytest.mark.parametrize("name", ["pathology_biopsy.txt", "pathology_surgery.txt"])
def test_the_synthetic_reports_offsets_are_their_sentences_exactly(name):
    text = (EXAMPLES / name).read_text(encoding="utf-8")
    found = facts.find(text, "breast")
    assert len(found) >= 15
    for f in found:
        assert text[f["start"]:f["end"]] == f["sentence"]


def test_clauses_and_spans_agree_and_a_long_clause_is_cut_at_spaces():
    text = "a " * 246 + "lympho-vascular invasion present " + "b " * 30
    pieces = facts.clauses(text)
    assert len(pieces) == 2 and pieces[1].startswith("lympho-vascular")
    assert pieces == [" ".join(text[s:e].split()) for s, e in facts.spans(text)]
    assert [len(p) for p in facts.clauses("x" * 1200)] == [500, 500, 200]
    assert facts.clauses("") == [] and facts.spans("  \n ") == []


def test_the_negation_window_never_starts_inside_a_word():
    text = "piano " + "w" * 76 + " margins are positive."
    assert text.index("margins") - facts.WINDOW == 3
    assert named(text, None) == {"Margins": "positive"}


@pytest.mark.parametrize("text", [
    ("ER positive (90%). HER2: negative (IHC 1+). Tumor size 2 cm. Possible margins positive. "
     * 2400)[:200_000],
    "x" * 200_000,
    "HER2 " * 40_000,
    "Margins" + " " * 199_000 + "x",
    ("Ki-67 " + "1" * 3 + " ") * 20_000,
    "positive for " + "ER and " * 28_000,
])
def test_a_200000_character_report_is_read_in_under_2_seconds(text):
    start = time.perf_counter()
    facts.read(text, "breast")
    assert time.perf_counter() - start < 2.0


def test_the_rule_sets_are_data_keyed_by_cancer():
    assert set(facts.RULES) == {"general", "breast"}
    assert set(facts.CORE) == {"breast"} and "HER2" in facts.CORE["breast"]
    assert "er" in facts.SYNONYMS["breast"] and "node" in facts.SYNONYMS["general"]
    assert facts.RULES_VERSION
