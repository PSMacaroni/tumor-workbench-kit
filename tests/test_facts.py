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
    ("HER2: equivocal.", "HER2", "equivocal"),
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


# ------------------------------------------------------------------ fix round 1 (the review)

def pairs(text, cancer="breast") -> set:
    return {(f["name"], f["value"]) for f in facts.find(text, cancer)}


def aside(text, cancer="breast") -> set:
    return {(f["name"], f["value"], f["why"]) for f in facts.set_aside(text, cancer)}


ROUND1 = [
    # 1. a dash used as a separator is not a sign
    ("Estrogen receptor - positive.", {("ER", "positive")}),
    ("HER2 - positive.", {("HER2", "positive")}),
    ("PR - positive (80%).", {("PR", "positive"), ("PR %", "80%")}),
    ("ESTROGEN RECEPTOR - POSITIVE, PROGESTERONE RECEPTOR - NEGATIVE.",
     {("ER", "positive"), ("PR", "negative")}),
    ("ER+/PR+/HER2-.", {("ER", "positive"), ("PR", "positive"), ("HER2", "negative")}),
    ("ER+ PR+ HER2-.", {("ER", "positive"), ("PR", "positive"), ("HER2", "negative")}),
    ("ER - PR positive.", {("PR", "positive")}),               # a dash between two names
    # 2. one receptor's value is never handed to another
    ("Tumor cells negative for HER2, ER positive.", {("HER2", "negative"), ("ER", "positive")}),
    ("ER/PR/HER2: +/+/-.", {("ER", "positive"), ("PR", "positive"), ("HER2", "negative")}),
    ("ER, PR, HER2: positive, positive, negative.",
     {("ER", "positive"), ("PR", "positive"), ("HER2", "negative")}),
    ("ER/PR/HER2: positive/positive/negative.",
     {("ER", "positive"), ("PR", "positive"), ("HER2", "negative")}),
    ("ER/PR/HER2: positive/negative.", set()),                  # counts differ: none read
    ("ER and PR are negative.", {("ER", "negative"), ("PR", "negative")}),
    ("Estrogen and progesterone receptors: positive.", {("ER", "positive"), ("PR", "positive")}),
    # 4. the two-answers guard looks past a sentence end
    ("HER2/NEU: positive. zero or 1+.", set()),
    # 8. a status beyond the first word, an N after a space, a pN suffix kept
    ("Estrogen receptor (clone SP1): positive.", {("ER", "positive")}),
    ("ER: strongly positive in 90% of cells.", {("ER", "positive"), ("ER %", "90%")}),
    ("ER weakly positive (5%).", {("ER", "positive"), ("ER %", "5%")}),
    ("pT2 N1 M0.", {("pT", "pT2"), ("pN", "pN1")}),
    ("pT2 NO MX.", {("pT", "pT2"), ("pN", "pN0")}),
    ("pT1c(m)NOMX.", {("pT", "pT1c"), ("pN", "pN0")}),
    ("pN0(i+).", {("pN", "pN0(i+)")}),
    ("pN1(sn).", {("pN", "pN1(sn)")}),
    # 9. a hedge counts only near its match; HER2 equivocal with its score is a result
    ("ER positive, PR negative, HER2 2+ equivocal.",
     {("ER", "positive"), ("PR", "negative"), ("HER2 IHC", "2+")}),
    ("HER2 (IHC): 2+, equivocal.", {("HER2 IHC", "2+")}),
    # 15. LVI, "k/n" after a label, and a negation that ends at the next fact
    ("LVI: present.", {("Lymphovascular invasion", "present")}),
    ("Lymph nodes: 0/3.", {("Lymph nodes positive", "0"), ("Lymph nodes examined", "3")}),
    ("ER positive, PR positive, HER2 negative, no LVI, Ki-67 20%.",
     {("ER", "positive"), ("PR", "positive"), ("HER2", "negative"),
      ("Lymphovascular invasion", "absent"), ("Ki-67", "20%")}),
]


@pytest.mark.parametrize("text, want", ROUND1)
def test_the_review_cases_read_the_value_the_report_states(text, want):
    assert pairs(text) == want


@pytest.mark.parametrize("text", [
    # 3. conditions; 5. another person or an earlier disease; 6. a differential or a plan
    "If HER2 positive, discuss anti-HER2 therapy.",
    "Recommend HER2 FISH, if amplified, trastuzumab.",
    "If ER positive, endocrine therapy.",
    "Mother had ER positive breast cancer.",
    "Family history: sister with breast cancer, ER negative.",
    "History of ER positive breast cancer.",
    "Clinical history: right breast cancer 2010, ER positive, HER2 negative.",
    "Prior left breast DCIS.",
    "Previous invasive lobular carcinoma of the contralateral breast.",
    "Differential diagnosis includes invasive lobular carcinoma.",
    "Plan: lumpectomy and sentinel lymph node biopsy.",
    "Plan: re-excision of margins.",
    "Recommend Nottingham grade 3 confirmation.",
])
def test_a_clause_in_another_context_states_no_fact_and_says_why(text):
    assert pairs(text) == set()
    assert aside(text) and {why for _, _, why in aside(text)} == {"context"}


@pytest.mark.parametrize("text", [
    "HER2 positive, pending FISH.", "ER positive (to be confirmed).",
    "Ki-67 20%, final count to follow.", "HER2 negative, awaiting the ISH result.",
])
def test_a_result_not_yet_final_is_hedged(text):
    assert pairs(text) == set() and {w for *_, w in aside(text)} == {"hedged"}


@pytest.mark.parametrize("text, name", [
    # 7. an adverse event's grade is not the tumour's
    ("Overall grade 3 adverse events in 20% of patients.", "Grade"),
    ("Combined grade 3/4 toxicity.", "Grade"),
    ("Histologic grade 3 neutropenia.", "Grade"),
    # 10. a range is read as no value
    ("Ki-67 10 - 20%.", "Ki-67"),
    ("Ki-67: 10 to 20%.", "Ki-67"),
    ("ER positive in 1 to 10% of cells.", "ER %"),
    ("Tumor is 2-3 mm from the closest margin.", "Closest margin"),
    ("ECOG 1/2.", "ECOG performance status"),
    ("ECOG 1 to 2.", "ECOG performance status"),
    ("Lymph nodes examined: 1,2.", "Lymph nodes examined"),
    ("Nottingham grade 1-2.", "Grade"),
])
def test_an_adverse_event_grade_and_a_range_give_no_fact(text, name):
    assert name not in named(text), named(text)


def test_overall_and_combined_still_read_before_histologic_or_nottingham():
    assert named("Overall histologic grade: 2.")["Grade"] == "2"
    assert named("Combined Nottingham grade 3.")["Grade"] == "3"
    assert named("Grade: overall 2.")["Grade"] == "2"


@pytest.mark.parametrize("text", ["HER2 3+ " * 25_000, "ER/PR/HER2: +/+/-. " * 10_000,
                                  "HER2: positive (IHC 0). " * 8_000])
def test_a_her2_dense_report_is_read_in_under_2_seconds(text):
    start = time.perf_counter()   # about 0.6 s on an idle machine
    facts.read(text, "breast")
    assert time.perf_counter() - start < 2.0


def test_canonical_names_and_the_data_tables():
    assert facts.CANONICAL["grade"] == "Grade" and facts.CANONICAL["her2 ihc"] == "HER2 IHC"
    assert {"Margins", "pT"} <= set(facts.RESECTION_ONLY["breast"])
    assert all(isinstance(why, str) and why and scope in ("after", "clause")
               for _, why, scope in facts.CONTEXT)
    assert "Mitotic count score" in facts.NO_ALERT["breast"]


# ------------------------------------------------------------------ fix round 2 (the re-review)

ROUND2 = [
    # C1. a control is not the result
    ("ER (positive control stained appropriately): negative.", {("ER", "negative")}),
    ("PR (positive internal control present): negative.", {("PR", "negative")}),
    ("HER2 (positive and negative controls appropriate): negative.", {("HER2", "negative")}),
    ("Estrogen receptor (positive control works, clone SP1): negative (0%).", {("ER", "negative")}),
    ("ER (positive, 90%).", {("ER", "positive"), ("ER %", "90%")}),
    # C2. a legend in a joined list gives nothing; intensities in joined values
    ("ER/PR/HER2: positive (90%), positive (40%), negative (1+).", set()),
    ("ER/PR: strongly positive/negative.", {("ER", "positive"), ("PR", "negative")}),
    # 1. values paired across a percent or a score; "&"; nothing when another status follows
    ("ER/PR: positive (95%)/negative (0%).", {("ER", "positive"), ("PR", "negative")}),
    ("ER, PR: positive (Allred 8), negative (Allred 0).", {("ER", "positive"), ("PR", "negative")}),
    ("ER & PR: positive & negative.", {("ER", "positive"), ("PR", "negative")}),
    ("ER/PR: positive, the other negative.", set()),
    # 2. a dash before a line break or a bracket is a separator
    ("The tumor is ER-\npositive and PR-\nnegative.", {("ER", "positive"), ("PR", "negative")}),
    ("HER2 - (see addendum).", set()),
    ("ER - (see comment).", set()),
    ("ER-.", {("ER", "negative")}),
    ("ER-/PR+.", {("ER", "negative"), ("PR", "positive")}),
    # I1. a correction is read: both values stand in the report
    ("ER positive, PR positive. Amended: PR negative on repeat (previous result in error).",
     {("ER", "positive"), ("PR", "positive"), ("PR", "negative")}),
    ("ER positive. Addendum: ER is negative on repeat testing, as previously discussed.",
     {("ER", "positive"), ("ER", "negative")}),
    # I2. a plan, condition or history word covers what comes after it (or right before it)
    ("Margins: positive (see comment), re-excision recommended.", {("Margins", "positive")}),
    ("Margins: positive; re-excision is recommended.", {("Margins", "positive")}),
    ("ER positive, plan endocrine therapy.", {("ER", "positive")}),
    ("HER2 positive, will undergo neoadjuvant therapy.", {("HER2", "positive")}),
    ("Nottingham grade 2, compared with the prior biopsy.", {("Grade", "2")}),
    # 6. a bound is not a value; 7. a leaning is a hedge
    ("ER positive (less than 1%).", {("ER", "positive")}),
    ("Ki-67 greater than 10%.", set()),
    ("Tumor is at least 2 mm from the closest margin.", set()),
    ("Favor invasive lobular carcinoma.", set()),
    # 8. synoptic lines, with the two-answers guard on the second
    ("Histologic grade (Nottingham): Grade 2 (score 6).",
     {("Grade", "2"), ("Nottingham score", "6")}),
    ("HER2 (ERBB2) by immunohistochemistry: Negative (Score 1+).",
     {("HER2", "negative"), ("HER2 IHC", "1+")}),
    ("HER2 (ERBB2) by immunohistochemistry: Positive (Score 1+).", {("HER2 IHC", "1+")}),
    # 5. bilateral beside breast, carcinoma or mastectomy
    ("Bilateral breast carcinoma.", {("Laterality", "bilateral")}),
    ("Specimen: bilateral mastectomy.", {("Specimen", "mastectomy")}),  # a procedure (round 3)
]


@pytest.mark.parametrize("text, want", ROUND2)
def test_the_re_review_cases_read_the_value_the_report_states(text, want):
    assert pairs(text) == want


def test_a_fact_read_in_a_correction_clause_is_marked():
    found = facts.find("ER positive. Addendum: ER is negative on repeat testing.", "breast")
    assert [(f["value"], f.get("correction")) for f in found] == [
        ("positive", None), ("negative", True)]
    assert aside("Favor invasive lobular carcinoma.") == {
        ("Histologic type", "invasive lobular carcinoma", "hedged")}


@pytest.mark.parametrize("text", ["ER/PR/" * 33_334, "ER/PR/HER2/" * 18_182,
                                  "ER / PR / " * 20_000, "ER (" * 50_000])
def test_runs_of_names_are_read_in_under_2_seconds(text):
    start = time.perf_counter()   # about 0.4 to 0.7 s on an idle machine
    facts.read(text[:200_000], "breast")
    assert time.perf_counter() - start < 2.0


# ------------------------------------------------------------------ fix round 3, and every round

NEG, POS = "negative", "positive"
ROUND3 = [
    # 1. HER2's own IHC score, from its own value in a joined list
    ("ER/PR/HER2: positive/positive/positive (1+).", {("HER2 IHC", "1+")}),
    ("ER/PR/HER2: negative/negative/negative (3+).", {("HER2 IHC", "3+")}),
    ("ER/PR/HER2: positive/positive/positive (score 0).", {("HER2 IHC", "0")}),
    ("ER, PR and HER2: positive, positive and positive (1+).", {("HER2 IHC", "1+")}),
    # 2. an amended report: both values read (the workbench picks neither); context still holds
    ("Amended report: ER is positive. ER negative was reported in error.",
     {("ER", POS), ("ER", NEG)}),
    ("Addendum: ER is positive; the previous result of ER negative was in error.",
     {("ER", POS), ("ER", NEG)}),
    ("Revised: ER negative (originally reported as ER positive).", {("ER", POS), ("ER", NEG)}),
    ("ER positive. Addendum: ER negative. Addendum 2: ER positive on third testing.",
     {("ER", POS), ("ER", NEG)}),
    ("HER2 negative. Treatment plan revised: will undergo neoadjuvant therapy if HER2 positive.",
     {("HER2", NEG)}),
    ("Clinical history (revised): left breast carcinoma, ER positive, diagnosed in 2015.", set()),
    ("Corrected history of contralateral breast carcinoma, HER2 positive.", set()),
    # 3. a dash at a line's end is a sign unless a lower-case status word starts the next line
    ("ER-\nPositive lymph nodes: 2/10.", {("ER", NEG), ("Lymph nodes positive", "2"),
                                           ("Lymph nodes examined", "10")}),
    ("HER2-\nPositive nodes: 3 of 12.", {("HER2", NEG)}),
    ("Receptors: PR-\nPositive margin: anterior.", {("PR", NEG)}),
    ("History of contralateral breast cancer -\nER positive.", {("ER", POS)}),
    ("No residual invasive carcinoma -\nER positive.", {("ER", POS)}),
    # 4. a status word of another fact after a joined list does not refuse it
    ("ER and PR positive, margins negative.", {("ER", POS), ("PR", POS), ("Margins", NEG)}),
    ("ER/PR positive, lymph nodes negative (0/3).",
     {("ER", POS), ("PR", POS), ("Lymph nodes positive", "0"), ("Lymph nodes examined", "3")}),
    # 5. signs
    ("ER+ (95%), PR+ (80%), HER2 negative.",
     {("ER", POS), ("ER %", "95%"), ("PR", POS), ("PR %", "80%"), ("HER2", NEG)}),
    ("ER+ (Allred 8).", {("ER", POS), ("ER Allred score", "8")}),
    ("ER- (0%).", {("ER", NEG), ("ER %", "0%")}),
    ("PR: -", {("PR", NEG)}),
    ("HER2: -", {("HER2", NEG)}),
    ("ER -, PR -, HER2 -", {("ER", NEG), ("PR", NEG), ("HER2", NEG)}),
    ("ER +/PR +/HER2 -", {("ER", POS), ("PR", POS), ("HER2", NEG)}),
    ("ER +/- (weak).", set()),
    # 6. bilateral disease only
    ("Clinical: bilateral breast MRI.", set()),
    ("Bilateral breast reduction specimens.", set()),
    ("Prophylactic bilateral mastectomy for left breast carcinoma.",
     {("Laterality", "left"), ("Specimen", "mastectomy")}),
    ("Bilateral invasive ductal carcinoma.",
     {("Laterality", "bilateral"), ("Histologic type", "invasive ductal carcinoma")}),
    # 7. a relative anywhere in the clause
    ("ER-positive breast cancer in her mother.", set()),
    ("ER positive breast carcinoma in her sister at age 45.", set()),
    # 8. bounds in symbols and words
    ("Ki-67: > 20%.", set()), ("ER < 1%.", set()), ("ER positive (≥ 90%).", {("ER", POS)}),
    ("Ki-67 > 14%.", set()), ("Ki-67 less than or equal to 10%.", set()),
    ("Ki-67 less than about 10%.", set()),
    # 9. nothing inside a control's brackets
    ("HER2 (positive control 3+): negative (1+).", {("HER2", NEG), ("HER2 IHC", "1+")}),
    ("ER (positive control 100%): negative (0%).", {("ER", NEG), ("ER %", "0%")}),
    # 10. a condition after a fact is a hedge; an earlier specimen right after it is context
    ("HER2 positive, if confirmed by FISH.", set()),
    ("ER positive in the previous specimen.", set()),
    # 11. HER2 equivocal with its score: the score is read, the status left unread
    ("HER2 (ERBB2) by immunohistochemistry: Equivocal (Score 2+).", {("HER2 IHC", "2+")}),
    ("ER/PR/HER2: positive/positive/equivocal (2+).",
     {("ER", POS), ("PR", POS), ("HER2 IHC", "2+")}),
]
# the sentences of round 1 that must read nothing (context, hedges, adverse events, ranges)
NOTHING = [
    "If HER2 positive, discuss anti-HER2 therapy.",
    "Recommend HER2 FISH, if amplified, trastuzumab.", "If ER positive, endocrine therapy.",
    "Mother had ER positive breast cancer.",
    "Family history: sister with breast cancer, ER negative.",
    "History of ER positive breast cancer.",
    "Clinical history: right breast cancer 2010, ER positive, HER2 negative.",
    "Prior left breast DCIS.", "Previous invasive lobular carcinoma of the contralateral breast.",
    "Differential diagnosis includes invasive lobular carcinoma.",
    "Plan: lumpectomy and sentinel lymph node biopsy.", "Plan: re-excision of margins.",
    "Recommend Nottingham grade 3 confirmation.",
    "Overall grade 3 adverse events in 20% of patients.", "Combined grade 3/4 toxicity.",
    "Histologic grade 3 neutropenia.", "Ki-67 10 - 20%.", "Ki-67: 10 to 20%.",
    "Tumor is 2-3 mm from the closest margin.", "ECOG 1/2.", "ECOG 1 to 2.",
    "Lymph nodes examined: 1,2.", "Nottingham grade 1-2.", "HER2 - (see addendum).",
    "ER - (see comment).",
]
REVIEW = ROUND1 + ROUND2 + ROUND3 + [(s, set()) for s in NOTHING] + [
    ("ER positive in 1 to 10% of cells.", {("ER", POS)}),
    ("ER - PR positive.", {("PR", POS)}),
]


@pytest.mark.parametrize("text, want", REVIEW)
def test_every_sentence_of_the_three_reviews_reads_as_expected(text, want):
    assert pairs(text) == want
