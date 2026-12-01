"""Drug names found in text, their classes, and the treatments given on a day (synthetic)."""
import re
import time

import pytest

from tumorkit import drugs, drugs_data
from tumorkit.model import Entry, add_version, new_file

NOW = "2026-01-01T00:00:00+00:00"


def test_names_are_found_once_in_order_longest_first():
    text = ("Synthetic note. Started Letrozole and palbociclib; later TRASTUZUMAB\n deruxtecan, "
            "then letrozole again. Not a drug: letrozoleX, cisplatinum.")
    assert drugs.agents(text) == ["letrozole", "palbociclib", "trastuzumab deruxtecan"]
    assert drugs.agents("trastuzumab and nab-paclitaxel") == ["trastuzumab", "nab-paclitaxel"]
    # a bone agent is given alongside since fix round 1b: read, but not an agent
    assert drugs.read("zoledronic   acid")["alongside"] == ["zoledronic acid"]
    assert drugs.agents("niraparib") == ["niraparib"]  # a class member is a name too
    for bad in (None, 5, b"letrozole", ["letrozole"]):
        assert drugs.agents(bad) == []


def test_classes_of_the_drugs_named():
    assert drugs.classes("anastrozole + ribociclib") == {"aromatase inhibitor", "CDK4/6 inhibitor"}
    assert drugs.classes("Fulvestrant") == {"SERD"}
    assert drugs.classes("doxorubicin") == set()          # a name with no class here
    assert drugs.classes(None) == set()
    assert drugs.classes("olaparib", cancer=" Breast ") == {"PARP inhibitor"}  # general rows


def test_the_data_is_keyed_general_lower_case_with_every_class_member_a_name():
    assert set(drugs.NAMES) == set(drugs.CLASSES) == {"general"}
    assert set(drugs.ENDOCRINE) == {"breast"}  # endocrine therapy means other things elsewhere
    assert drugs.ENDOCRINE.get("prostate", ()) == ()
    for names in drugs.NAMES.values():
        assert all(n == n.lower().strip() for n in names) and len(set(names)) == len(names)
    for table in drugs.CLASSES.values():
        for members in table.values():
            assert all(m == m.lower().strip() for m in members)
    assert set(drugs.ENDOCRINE["breast"]) <= set(drugs.CLASSES["general"])


def test_finding_names_in_a_long_text_is_fast():
    text = ("x " * 100_000) + "tamoxifen"
    started = time.perf_counter()
    assert drugs.agents(text) == ["tamoxifen"]
    assert time.perf_counter() - started < 2


def test_the_treatments_given_on_a_day():
    f = add_version(new_file("P-1", "Synthetic", "breast", now=NOW), [
        Entry(kind="treatment", name="Letrozole", date="2026-01-10", end_date="2026-03-09"),
        Entry(kind="treatment", name="Fulvestrant", date="2026-03-10"),        # goes on
        Entry(kind="treatment", name="Undated synthetic drug"),
        Entry(kind="procedure", name="Biopsy", date="2026-02-01"),
    ], "v", now=NOW)
    names = {d: [e.name for e in drugs.on(f, d)] for d in
             ("2026-01-09", "2026-01-10", "2026-03-09", "2026-03-10", "2027-01-01")}
    assert names == {"2026-01-09": [], "2026-01-10": ["Letrozole"], "2026-03-09": ["Letrozole"],
                     "2026-03-10": ["Fulvestrant"], "2027-01-01": ["Fulvestrant"]}
    g = add_version(f, withdraw=[f.entries[1].id], event="wrong", now=NOW)
    assert drugs.on(g, "2027-01-01") == []
    for bad in (None, "soon", "2026-02-30", 20260101):
        assert drugs.on(f, bad) == []


# --------------------------------------------------------------------------- v0.2: the general list

# the list as it was before v0.2: these names keep exactly these classes (other parts rely on it)
BEFORE_NAMES = (
    "doxorubicin", "epirubicin", "cyclophosphamide", "paclitaxel", "nab-paclitaxel", "docetaxel",
    "carboplatin", "cisplatin", "capecitabine", "gemcitabine", "eribulin", "vinorelbine",
    "methotrexate", "fluorouracil", "letrozole", "anastrozole", "exemestane", "tamoxifen",
    "fulvestrant", "elacestrant", "camizestrant", "goserelin", "leuprolide", "palbociclib",
    "ribociclib", "abemaciclib", "alpelisib", "inavolisib", "capivasertib", "everolimus",
    "trastuzumab deruxtecan", "trastuzumab emtansine", "trastuzumab", "pertuzumab", "lapatinib",
    "neratinib", "tucatinib", "olaparib", "talazoparib", "pembrolizumab", "atezolizumab",
    "sacituzumab govitecan")  # denosumab and zoledronic acid: given alongside since round 1b
BEFORE_CLASSES = {
    "aromatase inhibitor": ("letrozole", "anastrozole", "exemestane"),
    "SERM": ("tamoxifen", "toremifene"),
    "SERD": ("fulvestrant", "elacestrant", "camizestrant", "imlunestrant", "giredestrant"),
    "CDK4/6 inhibitor": ("palbociclib", "ribociclib", "abemaciclib"),
    "PI3Kα inhibitor": ("alpelisib", "inavolisib", "taselisib"),
    "PARP inhibitor": ("olaparib", "talazoparib", "niraparib", "rucaparib", "veliparib"),
    "platinum": ("carboplatin", "cisplatin"),
}


def test_names_held_before_keep_their_reading_and_their_classes():
    before = set(BEFORE_NAMES) | {m for ms in BEFORE_CLASSES.values() for m in ms}
    for name in before:
        assert drugs.agents(name) == [name]
        assert drugs.agents(name.upper()) == [name]
        assert drugs.classes(name) == {c for c, ms in BEFORE_CLASSES.items() if name in ms}
        assert drugs.classes(name, "breast") == drugs.classes(name)
    assert drugs.ENDOCRINE == {"breast": ("aromatase inhibitor", "SERM", "SERD")}


def test_the_names_the_old_list_missed():
    assert drugs.agents("Pemetrexed, osimertinib, nivolumab, ramucirumab") == [
        "pemetrexed", "osimertinib", "nivolumab", "ramucirumab"]
    assert drugs.classes("osimertinib + ramucirumab") == {
        "EGFR tyrosine kinase inhibitor", "VEGF pathway antibody or trap"}
    assert drugs.classes("oxaliplatin") == {"platinum"}
    assert drugs.classes("imatinib") == {"BCR-ABL inhibitor", "KIT/PDGFRA inhibitor"}


def test_an_alias_reads_as_its_generic_name():
    assert drugs.agents("Herceptin + Perjeta") == ["trastuzumab", "pertuzumab"]
    assert drugs.agents("5-FU") == ["fluorouracil"] == drugs.agents("5fu")
    r = drugs.read("Keytruda (pembrolizumab) and T-DXd")
    assert r["agents"] == ["pembrolizumab", "trastuzumab deruxtecan"]
    assert r["aliases"] == {"keytruda": "pembrolizumab", "t-dxd": "trastuzumab deruxtecan"}
    assert r["rest"] == []


@pytest.mark.parametrize("alias, generic", sorted(drugs_data.ALIASES.items()))
def test_each_alias(alias, generic):
    r = drugs.read(alias.upper())
    assert r["agents"] + r["alongside"] == [generic] and r["rest"] == []
    assert r["aliases"] == {alias: generic}
    assert drugs.alias_of(alias.title()) == generic and drugs.known(alias)


def _agents(acronym: str) -> list[str]:
    """A regimen's components that are agents, in order."""
    return [p for p in drugs_data.REGIMENS[acronym] if p not in drugs_data.ALONGSIDE]


@pytest.mark.parametrize("acronym, parts", sorted(drugs_data.REGIMENS.items()))
def test_each_regimen_reads_as_its_components_in_order(acronym, parts):
    r = drugs.read(acronym)
    assert r["agents"] == _agents(acronym) and r["regimens"] == [acronym]
    assert r["alongside"] == [p for p in parts if p in drugs_data.ALONGSIDE]
    assert r["rest"] == [] and drugs.regimen(acronym.lower()) == parts
    assert drugs.agents(f"{acronym} x6") == _agents(acronym)  # a schedule word beside it


def test_folfox_and_leucovorin():
    r = drugs.read("FOLFOX")
    assert (r["agents"], r["alongside"]) == (["fluorouracil", "oxaliplatin"], ["leucovorin"])
    assert drugs.agents("mFOLFOX6 + bevacizumab") == ["fluorouracil", "oxaliplatin",
                                                     "bevacizumab"]
    assert drugs.classes("FOLFOX") == {"platinum", "reduced folate"}  # agents and alongside
    r = drugs.read("VRd")
    assert (r["agents"], r["alongside"]) == (["bortezomib", "lenalidomide"], ["dexamethasone"])
    r = drugs.read("R-CHOP")
    assert r["agents"] == ["rituximab", "cyclophosphamide", "doxorubicin", "vincristine"]
    assert r["alongside"] == ["prednisone"]


@pytest.mark.parametrize("written_out, acronym", [
    ("Oxaliplatin + 5-FU + leucovorin", "FOLFOX"),
    ("Bortezomib + lenalidomide + dexamethasone", "VRd"),
    ("Rituximab, cyclophosphamide, doxorubicin, vincristine, prednisone", "R-CHOP"),
    ("Fluorouracil and leucovorin", "5-FU/LV")])
def test_a_regimen_written_out_reads_the_same_drugs_as_its_acronym(written_out, acronym):
    a, b = drugs.read(written_out), drugs.read(acronym)
    assert set(a["agents"]) == set(b["agents"]) and set(a["alongside"]) == set(b["alongside"])
    assert a["rest"] == b["rest"] == []


@pytest.mark.parametrize("text", [
    "MAP 65", "Vitals: MAP 65", "BP 120/80, MAP 65", "PCV 13", "PCV 20", "VAC 125", "EC 50",
    "Epoch 2", "500 mg PO AC", "Ondansetron 8 mg PO AC", "IPI score 3", "R-IPI high"])
def test_a_short_acronym_beside_a_number_a_dose_or_a_drug_is_not_a_regimen(text):
    r = drugs.read(text)
    assert r["agents"] == [] and r["regimens"] == []


def test_ac_on_a_prescription_is_before_meals():
    r = drugs.read("Ondansetron 8 mg PO AC")
    assert (r["agents"], r["alongside"], r["rest"]) == ([], ["ondansetron"], [])
    assert drugs.read("500 mg PO AC")["rest"] == ["AC"]  # no drug in its stretch: kept
    # elsewhere a refused acronym stays in rest, timing word or not
    assert drugs.read("She received AC")["rest"] == ["She received AC"]
    assert drugs.read("MAP 65")["rest"] == ["MAP 65"] and drugs.read("PRN")["rest"] == ["PRN"]


@pytest.mark.parametrize("text", ["Denosumab", "Zoledronic acid 4 mg IV", "Xgeva", "Prolia",
                                  "Zometa", "Pamidronate", "Ibandronate"])
def test_a_bone_agent_is_given_alongside(text):
    r = drugs.read(text)
    assert r["agents"] == [] and len(r["alongside"]) == 1 and r["rest"] == []
    assert drugs.classes(text) == {"bone-modifying agent"}


@pytest.mark.parametrize("text, agents", [
    ("Rituximab CHOP", ["rituximab", "cyclophosphamide", "doxorubicin", "vincristine"]),
    ("Rituximab EPOCH", ["rituximab", "etoposide", "vincristine", "cyclophosphamide",
                         "doxorubicin"]),
    ("Docetaxel AC", ["docetaxel", "doxorubicin", "cyclophosphamide"]),
    ("dd AC", ["doxorubicin", "cyclophosphamide"]),
    ("dose-dense AC x4", ["doxorubicin", "cyclophosphamide"]),
    ("dose dense AC", ["doxorubicin", "cyclophosphamide"])])
def test_an_agent_or_a_schedule_word_beside_a_short_acronym_does_not_stop_it(text, agents):
    r = drugs.read(text)
    assert (r["agents"], r["rest"]) == (agents, [])


@pytest.mark.parametrize("text", ["Ipi/nivo", "Ipi + nivo", "nivo/ipi", "Nivolumab + ipi",
                                  "Ipi-nivo", "Ipi and nivolumab", "Opdivo, ipi"])
def test_ipi_is_ipilimumab_beside_nivolumab(text):
    r = drugs.read(text)
    assert set(r["agents"]) == {"ipilimumab", "nivolumab"} and r["rest"] == []
    assert r["aliases"].get("ipi") == "ipilimumab"


@pytest.mark.parametrize("text, acronym", [
    ("AC x4", "AC"), ("AC q3w", "AC"), ("EC x 4 cycles", "EC"), ("PCV", "PCV"),
    ("Control arm AC x4", "AC"), ("Adjuvant AC", "AC"), ("AC chemotherapy", "AC")])
def test_a_short_acronym_alone_or_beside_schedule_words_is_a_regimen(text, acronym):
    assert drugs.read(text)["regimens"] == [acronym]
    assert drugs.read(text)["agents"] == _agents(acronym)


@pytest.mark.parametrize("variant, plain", [
    ("FOLFOX6", "FOLFOX"), ("FOLFOX4", "FOLFOX"), ("mFOLFOX-6", "FOLFOX"), ("mFOLFOX 6", "FOLFOX"),
    ("RCHOP", "R-CHOP"), ("R CHOP", "R-CHOP"), ("R-CHOP21", "R-CHOP"), ("R-CHOP-14", "R-CHOP"),
    ("DA-EPOCH-R", "R-EPOCH"), ("Dara-VRd", "Daratumumab + VRd"), ("FEC100", "FEC"),
    ("TDM1", "T-DM1"), ("5 FU", "5-FU"), ("R-DHAP", "Rituximab + DHAP"),
    ("R DHAP", "Rituximab + DHAP"), ("D-VRd", "Daratumumab + VRd"),
    ("R-CHOEP", "Rituximab + CHOEP"), ("R-GDP", "Rituximab + GDP")])
def test_a_variant_spelling_reads_the_same_drugs(variant, plain):
    a, b = drugs.read(variant), drugs.read(plain)
    assert set(a["agents"]) == set(b["agents"]) and a["rest"] == [], variant
    assert set(a["alongside"]) == set(b["alongside"])


@pytest.mark.parametrize("text", [
    "CT of the chest", "act now", "the cap was removed", "chop the onions", "Map of the liver",
    "ice on the knee", "a tip from the nurse", "EC referral", "an epoch of stable disease",
    "VAC dressing changed", "TCH result pending"])
def test_short_acronyms_and_ordinary_words_are_not_read_as_regimens(text):
    r = drugs.read(text)
    assert r["agents"] == [] and r["regimens"] == []


def test_short_acronyms_standing_alone_are_read():
    assert drugs.agents("AC x4") == ["doxorubicin", "cyclophosphamide"]
    assert drugs.agents("AC-T") == ["doxorubicin", "cyclophosphamide", "paclitaxel"]
    assert drugs.agents("ddAC followed by weekly paclitaxel") == [
        "doxorubicin", "cyclophosphamide", "paclitaxel"]
    assert drugs.agents("Adjuvant AC, then paclitaxel") == [
        "doxorubicin", "cyclophosphamide", "paclitaxel"]
    assert drugs.read("She received AC")["regimens"] == []  # in a sentence: not read
    assert drugs.read("Rituximab-CHOP")["agents"] == _agents("R-CHOP")
    assert drugs.agents("AC followed by paclitaxel") == [
        "doxorubicin", "cyclophosphamide", "paclitaxel"]
    assert drugs.read("R-CHOP x6")["regimens"] == ["R-CHOP"]


def test_longest_name_first():
    assert drugs.agents("nab-paclitaxel") == ["nab-paclitaxel"]
    assert drugs.agents("trastuzumab deruxtecan") == ["trastuzumab deruxtecan"]
    assert drugs.agents("ado-trastuzumab emtansine") == ["trastuzumab emtansine"]
    assert drugs.agents("R-CHOP") == ["rituximab", "cyclophosphamide", "doxorubicin",
                                      "vincristine"]


@pytest.mark.parametrize("text, drug", [
    ("Trastuzumab-deruxtecan", "trastuzumab deruxtecan"),
    ("Trastuzumab-emtansine", "trastuzumab emtansine"),
    ("ado-trastuzumab", "trastuzumab emtansine"), ("fam-trastuzumab", "trastuzumab deruxtecan"),
    ("nab paclitaxel", "nab-paclitaxel"), ("albumin-bound paclitaxel", "nab-paclitaxel"),
    ("paclitaxel protein-bound particles", "nab-paclitaxel"),
    ("Sacituzumab-govitecan", "sacituzumab govitecan"),
    ("pegylated liposomal doxorubicin", "pegylated liposomal doxorubicin"),
    ("Doxil", "pegylated liposomal doxorubicin"), ("Caelyx", "pegylated liposomal doxorubicin"),
    ("liposomal irinotecan", "liposomal irinotecan"), ("Onivyde", "liposomal irinotecan"),
    ("calcium folinate", None), ("Leuprorelin", "leuprolide"), ("Busulphan", "busulfan"),
    ("Tioguanine", "thioguanine"), ("Mitomycin C", "mitomycin"),
    ("Vincristine sulphate", "vincristine")])
def test_a_longer_name_is_never_read_as_the_shorter_drug(text, drug):
    r = drugs.read(text)
    assert r["agents"] == ([drug] if drug else []) and r["rest"] == [], text
    if drug is None:
        assert r["alongside"] == ["leucovorin"]


@pytest.mark.parametrize("text", ["Carboplatin-Paclitaxel", "carboplatin/paclitaxel",
                                  "CARBOPLATIN + PACLITAXEL", "Carboplatin and Paclitaxel",
                                  "carboplatin,paclitaxel"])
def test_a_hyphen_slash_or_plus_between_names_reads_both(text):
    assert drugs.read(text) == {"agents": ["carboplatin", "paclitaxel"], "regimens": [],
                                "aliases": {}, "rest": [], "alongside": []}


def test_a_biologics_four_letter_suffix_is_part_of_its_name():
    assert drugs.agents("fam-trastuzumab deruxtecan-nxki") == ["trastuzumab deruxtecan"]
    assert drugs.read("Trastuzumab-dkst")["rest"] == []
    assert drugs.read("bevacizumab-awwb + FOLFIRI")["agents"] == [
        "bevacizumab", "fluorouracil", "irinotecan"]
    assert drugs.known("rituximab-abbs") and drugs.alias_of("rituximab-abbs") is None
    # a small molecule has no such suffix; a name the list holds is never taken for one
    assert drugs.read("Erlotinib-abcd")["rest"] == ["abcd"]
    assert drugs.read("Nivolumab-carbo")["agents"] == ["nivolumab", "carboplatin"]
    assert drugs.read("trastuzumab-pertuzumab")["agents"] == ["trastuzumab", "pertuzumab"]


def test_rest_says_what_was_not_read():
    assert drugs.read("Carboplatin AUC 5 + Pemetrexed 500 mg/m2 q3w")["rest"] == []
    assert drugs.read("Docetaxel Ramucirumab study drug")["rest"] == ["study drug"]
    for text in ("Paclitaxel 80 mg/m² weekly IV", "Carboplatin (AUC5) D1 q21d x6",
                 "Capecitabine 1000 mg/m2 PO BID d1-14", "Cisplatin in saline, 1 h",
                 "Arm B: nivolumab 240 mg every 2 weeks", "Leuprolide acetate SC",
                 "Pembrolizumab maintenance C3D1", "Trastuzumab/hyaluronidase-oysk SC",
                 "Radiotherapy", "Chemotherapy"):
        assert drugs.read(text)["rest"] == [], text
    assert drugs.read("Carboplatin or cisplatin")["rest"] == ["or"]
    # an unknown drug code is kept
    assert drugs.read("Drugx 2.5 mg and 9-ab")["rest"] == ["Drugx", "9-ab"]


# the course names of tests/test_workbench_treatment.py (test_how_a_course_name_is_read), read
# here the way drugs.read reads them: every one is read whole but Drugx
@pytest.mark.parametrize("name, agents", [
    ("Paclitaxel 80 mg/m2 weekly", ["paclitaxel"]), ("Paclitaxel 80 mg/m²", ["paclitaxel"]),
    ("Docetaxel 75 mg/m2 every 3 weeks", ["docetaxel"]),
    ("Carboplatin (AUC 5) + Pemetrexed (500 mg/m2)", ["carboplatin", "pemetrexed"]),
    ("Carboplatin AUC5 / Paclitaxel 175 mg/m2", ["carboplatin", "paclitaxel"]),
    ("Cycle 3 Pemetrexed", ["pemetrexed"]), ("Pemetrexed C3D1", ["pemetrexed"]),
    ("Pemetrexed (Alimta)", ["pemetrexed"]), ("3-weekly pemetrexed", ["pemetrexed"]),
    ("Docetaxel Ramucirumab", ["docetaxel", "ramucirumab"]),
    ("R-CHOP x6", _agents("R-CHOP")), ("FOLFOX", _agents("FOLFOX")),
    ("Paclitaxel weekly x12", ["paclitaxel"]), ("Docetaxel cycle 3", ["docetaxel"]),
    ("Trastuzumab (Herceptin)", ["trastuzumab"]), ("Pemetrexed q3w D1", ["pemetrexed"]),
    ("5-FU", ["fluorouracil"]), ("10-mg", []), ("Radiotherapy", []), ("Chemotherapy", []),
    ("Capecitabine 1000 mg/m2 twice daily", ["capecitabine"]),
    ("Gemcitabine 1000 mg/m2 on days 1 and 8", ["gemcitabine"]),
    ("Capecitabine BID d1-14", ["capecitabine"]), ("Trastuzumab IV", ["trastuzumab"]),
    ("Trastuzumab SC", ["trastuzumab"]), ("Oral vinorelbine", ["vinorelbine"]),
    ("Docetaxel x 6", ["docetaxel"]), ("Docetaxel q 3 weeks", ["docetaxel"]),
    ("Docetaxel plus Carboplatin", ["docetaxel", "carboplatin"]),
    ("Docetaxel with Carboplatin", ["docetaxel", "carboplatin"]),
    ("Docetaxel then Carboplatin", ["docetaxel", "carboplatin"]),
    ("Docetaxel followed by Carboplatin", ["docetaxel", "carboplatin"]),
    ("Docetaxel; Pemetrexed", ["docetaxel", "pemetrexed"]), ("Arm A: Docetaxel", ["docetaxel"]),
    ("Arm 2b: Docetaxel", ["docetaxel"]), ("Docetaxel + saline", ["docetaxel"]),
    ("Paclitaxel in 250 ml saline", ["paclitaxel"]),
    ("Carboplatin-Paclitaxel", ["carboplatin", "paclitaxel"]),
    ("Trastuzumab-hyaluronidase", ["trastuzumab"]),
    ("Trastuzumab and hyaluronidase-oysk", ["trastuzumab"]),
    ("nab-paclitaxel", ["nab-paclitaxel"]), ('"Pemetrexed"', ["pemetrexed"]),
    ("Pemetrexed (Alimta", ["pemetrexed"]),
])
def test_the_treatment_workbenchs_course_names(name, agents):
    assert drugs.read(name)["agents"] == agents and drugs.read(name)["rest"] == []


def test_an_unknown_name_beside_a_known_one_is_the_rest():
    assert drugs.read("Drugx-Paclitaxel") == {"agents": ["paclitaxel"], "regimens": [],
                                              "aliases": {}, "rest": ["Drugx"],
                                              "alongside": []}


# a reviewer's probes of drugs.read as the one reader of course names
@pytest.mark.parametrize("text, agents", [
    ("Trastuzumab-dkst", ["trastuzumab"]), ("Bevacizumab-awwb", ["bevacizumab"]),
    ("ado-trastuzumab emtansine", ["trastuzumab emtansine"]),
    ("fam-trastuzumab deruxtecan-nxki", ["trastuzumab deruxtecan"]),
    ("Herceptin", ["trastuzumab"]), ("FOLFOX", ["fluorouracil", "oxaliplatin"]),
    ("FOLFOX-6", ["fluorouracil", "oxaliplatin"]), ("mFOLFOX6", ["fluorouracil", "oxaliplatin"]),
    ("T-DM1", ["trastuzumab emtansine"]), ("T-DXd", ["trastuzumab deruxtecan"]),
    ("Abraxane", ["nab-paclitaxel"]), ("5-FU/LV", ["fluorouracil"]),
    ("Docetaxel every 3 wks", ["docetaxel"]), ("Docetaxel q3", ["docetaxel"]),
    ("Docetaxel q3wk", ["docetaxel"]), ("Docetaxel q3 weeks", ["docetaxel"]),
    ("Docetaxel C1-6", ["docetaxel"]), ("Docetaxel D 1, 8", ["docetaxel"]),
    ("Docetaxel C 3", ["docetaxel"]), ("Capecitabine tablets", ["capecitabine"]),
    ("Capecitabine tablet", ["capecitabine"]), ("Temozolomide capsules", ["temozolomide"]),
    ("Temozolomide capsule", ["temozolomide"]), ("Trastuzumab IVPB", ["trastuzumab"]),
    ("Arm A: Docetaxel", ["docetaxel"]), ("Arm 1 Docetaxel", ["docetaxel"]),
    ("Arm 2b: Docetaxel", ["docetaxel"]),
    ("Control arm AC x4", ["doxorubicin", "cyclophosphamide"]),
    ("“Docetaxel” – ‘Carboplatin’ — «Pemetrexed»",
     ["docetaxel", "carboplatin", "pemetrexed"]),
    ("Carboplatin–Paclitaxel", ["carboplatin", "paclitaxel"]),
])
def test_what_a_reviewer_probed(text, agents):
    r = drugs.read(text)
    assert (r["agents"], r["rest"]) == (agents, [])


def test_a_lone_letter_is_left_unread_unless_a_number_or_an_arm_explains_it():
    assert drugs.read("AC then T") == {"agents": ["doxorubicin", "cyclophosphamide"],
                                       "alongside": [], "regimens": ["AC"], "aliases": {},
                                       "rest": ["T"]}  # T is not an alias: it stays unread
    assert drugs.read("Docetaxel x")["rest"] == ["x"]
    assert drugs.read("Arm AB Docetaxel")["rest"] == ["AB"]  # two letters label no arm


def test_rest_is_one_part_per_unknown_name():
    assert drugs.read("Drugx followed by Drugy")["rest"] == ["Drugx", "Drugy"]
    assert drugs.read("Drugx then Drugy, Drugz")["rest"] == ["Drugx", "Drugy", "Drugz"]
    for quoted in ("“Drugx”", "‘Drugx’", "«Drugx»", "'Drugx'",
                   "–Drugx—"):
        assert drugs.read(quoted)["rest"] == ["Drugx"]
    assert drugs.read("Drugx Drugy")["rest"] == ["Drugx Drugy"]  # the limit: no separator


def test_a_drug_given_alongside_is_read_apart():
    r = drugs.read("Docetaxel with dexamethasone premedication")
    assert (r["agents"], r["alongside"], r["rest"]) == (["docetaxel"], ["dexamethasone"], [])
    r = drugs.read("Pemetrexed + folic acid + vitamin B12; Zofran")
    assert r["agents"] == ["pemetrexed"]
    assert r["alongside"] == ["folic acid", "cyanocobalamin", "ondansetron"]
    assert drugs.agents("Leucovorin rescue") == []
    assert drugs.classes("Dexamethasone") == {"corticosteroid"}  # classes read both
    # a regimen acronym that names one does not make it an agent
    assert "prednisone" not in drugs.agents("CHOP") and drugs.read("CHOP")["alongside"] == [
        "prednisone"]
    assert drugs.read("FOLFOX + leucovorin")["alongside"] == ["leucovorin"]
    assert drugs.read("Pegfilgrastim-jmdb")["alongside"] == ["pegfilgrastim"]
    assert "supportive" not in drugs_data.CLASSES and "supportive" not in drugs_data.DEFINITIONS


def test_the_small_gaps():
    assert drugs.read("IPI score 3")["agents"] == [] and not drugs.known("ipi")  # alone: no drug
    assert drugs.read("IPI score 3")["rest"] == ["IPI score"]
    assert drugs.read("7+3")["rest"] == ["7+3"] and drugs.read("100 mg")["rest"] == []
    assert drugs.read("Rituximab and hyaluronidase human")["rest"] == []
    assert drugs.read("Cytarabine 7+3")["rest"] == ["7+3"]
    assert drugs.classes("Sunitinib") >= {"KIT/PDGFRA inhibitor"}


# fix round 2: every sentence the re-review probed
AC_DRUGS = ["doxorubicin", "cyclophosphamide"]


@pytest.mark.parametrize("text, agents", [
    ("AC 60/600 mg/m2", AC_DRUGS), ("AC 60/600 mg/m2 q2w x4", AC_DRUGS), ("AC 60/600", AC_DRUGS),
    ("EC 90/600", ["epirubicin", "cyclophosphamide"]),
    ("Docetaxel AC", ["docetaxel", *AC_DRUGS]),
    ("Rituximab CHOP", ["rituximab", "cyclophosphamide", "doxorubicin", "vincristine"]),
    ("AC x4", AC_DRUGS), ("AC q3w", AC_DRUGS), ("dd AC", AC_DRUGS),
    ("AC chemotherapy", AC_DRUGS), ("Adjuvant chemotherapy (AC x4)", AC_DRUGS),
    ("Docetaxel (AC)", ["docetaxel", *AC_DRUGS]),
    ("Doxil", ["pegylated liposomal doxorubicin"]),
    ("Liposomal doxorubicin", ["pegylated liposomal doxorubicin"]),
    ("Doxorubicin liposomal", ["pegylated liposomal doxorubicin"]),
    ("PEGylated doxorubicin", ["pegylated liposomal doxorubicin"]),
    ("PLD 40 mg/m2", ["pegylated liposomal doxorubicin"]),
    ("Irinotecan liposomal", ["liposomal irinotecan"]),
    ("Nanoliposomal irinotecan", ["liposomal irinotecan"]),
    ("trastuzumab–deruxtecan", ["trastuzumab deruxtecan"]),
    ("trastuzumab—deruxtecan", ["trastuzumab deruxtecan"]),
    ("trastuzumab‑deruxtecan", ["trastuzumab deruxtecan"]),
    ("Week 5-FU", ["fluorouracil"]), ("5 FU 400 mg/m2", ["fluorouracil"]),
    ("Bevacizumab-awwb", ["bevacizumab"]), ("Rituximab-abbs", ["rituximab"]),
    ("Pegfilgrastim-jmdb", []), ("Trastuzumab-dkst", ["trastuzumab"])])
def test_what_round_2_must_read(text, agents):
    r = drugs.read(text)
    assert (r["agents"], r["rest"]) == (agents, []), text


@pytest.mark.parametrize("text, rest", [
    ("AC 4", ["AC 4"]), ("MAP 65", ["MAP 65"]), ("PCV 13", ["PCV 13"]),
    ("She received AC", ["She received AC"]), ("500 mg PO AC", ["AC"]), ("PRN", ["PRN"]),
    ("BEAM radiation", ["BEAM"]), ("Beam radiotherapy", ["Beam"]), ("VAC therapy", ["VAC"]),
    ("ICE therapy", ["ICE"]), ("Mean arterial pressure (MAP)", ["Mean arterial pressure", "MAP"]),
    ("packed cell volume (PCV)", ["packed cell volume", "PCV"]),
    ("acromioclavicular (AC) joint", ["acromioclavicular", "AC", "joint"]),
    ("Dr. Beam", ["Dr Beam"]), ("Dr. Chop", ["Dr Chop"]), ("Mr. Ice", ["Mr Ice"]),
    ("Week 5 FU visit", ["FU visit"]), ("Day 5 FU", ["FU"]),
    ("Liposomal cytarabine", ["Liposomal cytarabine"]),
    ("Liposomal vincristine", ["Liposomal vincristine"]),
    ("Cytarabine liposome", ["Cytarabine liposome"]),
    ("IPI score 3", ["IPI score"]), ("LV function", ["LV function"])])
def test_what_round_2_must_not_read_and_keeps_in_rest(text, rest):
    r = drugs.read(text)
    assert (r["agents"], r["regimens"], r["rest"]) == ([], [], rest), text


@pytest.mark.parametrize("text, agents, alongside", [
    ("Ondansetron PRN", [], ["ondansetron"]), ("Ondansetron 8 mg PO AC", [], ["ondansetron"]),
    ("Letrozole daily HS", ["letrozole"], []), ("Capecitabine BID AC", ["capecitabine"], []),
    ("Abiraterone daily AC", ["abiraterone"], []), ("Lapatinib daily AC", ["lapatinib"], []),
    ("Docetaxel week 5 FU", ["docetaxel"], []),
    ("IPI 3, on nivolumab", ["nivolumab"], []), ("Nivolumab (IPI 2)", ["nivolumab"], []),
    ("R-IPI high; nivolumab", ["nivolumab"], []),
    ("IPI score 3. Started nivolumab.", ["nivolumab"], []),
    ("5FU/LV", ["fluorouracil"], ["leucovorin"]), ("5-FU + LV", ["fluorouracil"], ["leucovorin"]),
    ("Rituximab-Bend", ["rituximab"], []), ("Bevacizumab-Cape", ["bevacizumab"], []),
    ("Pembrolizumab-Carb", ["pembrolizumab"], []), ("Trastuzumab-Pert", ["trastuzumab"], [])])
def test_what_round_2_reads_beside_a_drug(text, agents, alongside):
    r = drugs.read(text)
    assert (r["agents"], r["alongside"]) == (agents, alongside), text
    assert ("ipilimumab" not in r["agents"]) and r["regimens"] == []
    if text.endswith(("-Bend", "-Cape", "-Carb", "-Pert")):
        assert r["rest"] == [text.split("-")[1]]  # a drug's abbreviation is never a suffix
    elif "IPI" not in text and "FU" not in text.split()[-1:]:
        assert r["rest"] == [], text


@pytest.mark.parametrize("text", [
    "Benadryl", "Pepcid", "Solu-Medrol", "Medrol", "Hydrocortisone", "G-CSF", "GCSF", "Udenyca",
    "Zarxio", "Granix", "Aloxi", "Kytril", "Akynzeo", "Fusilev", "Reclast", "Wyost",
    "Sargramostim", "Clodronate", "Alendronate", "tbo-filgrastim"])
def test_the_premedications_and_bone_agents_a_record_names_are_given_alongside(text):
    r = drugs.read(text)
    assert r["agents"] == [] and len(r["alongside"]) == 1 and r["rest"] == [], text


# fix round 3
GUARDED = sorted(k for k in drugs_data.REGIMENS
                 if len(k) <= 3 or k.lower() in drugs_data.WORD_REGIMENS)


@pytest.mark.parametrize("acronym", GUARDED)
def test_a_short_acronym_carries_as_many_doses_as_it_has_agents(acronym):
    n = len(_agents(acronym))
    right = f"{acronym} " + "/".join(["10"] * n) + " mg/m2"
    wrong = f"{acronym} " + "/".join(["10"] * (n + 1))
    assert drugs.read(right)["regimens"] == [acronym] and drugs.read(right)["rest"] == []
    r = drugs.read(wrong)
    assert r["regimens"] == [] and r["rest"] == [wrong], wrong  # kept with its numbers


@pytest.mark.parametrize("text, rest", [
    ("ICE 8/10", ["ICE 8/10"]), ("Wound VAC 125/25", ["Wound VAC 125/25"]),
    ("VAC 125/50", ["VAC 125/50"]), ("Patient MAP 120/80 mmHg", ["Patient MAP 120/80 mmHg"]),
    ("Mean arterial pressure (MAP 65/80)", ["Mean arterial pressure", "MAP 65/80"]),
    ("PCV 13/20", ["PCV 13/20"]), ("EC 50/50 mix", ["EC 50/50 mix"]),
    ("EC 10/12/2026", ["EC 10/12/2026"]), ("AC 60 mg/m2", ["AC 60"]),
    ("Pembrolizumab PC x4", ["PC"]), ("Pembrolizumab PC", ["PC"]),
    ("Dexamethasone AC", ["AC"]), ("Ondansetron AC", ["AC"]),
    ("Non-liposomal doxorubicin", ["Non-liposomal doxorubicin"]),
    ("Non-pegylated liposomal doxorubicin", ["Non-pegylated liposomal doxorubicin"]),
    ("non liposomal irinotecan", ["non liposomal irinotecan"]),
    ("Cytarabine (liposomal)", ["Cytarabine liposomal"]),
    ("Vincristine sulfate liposome", ["Vincristine sulfate liposome"]),
    ("Weeks 1-5 FU", ["FU"]), ("D1-5 FU", ["FU"])])
def test_what_round_3_refuses_keeps_in_rest(text, rest):
    r = drugs.read(text)
    assert r["regimens"] == [] and r["rest"] == rest, text
    assert not {"doxorubicin", "pegylated liposomal doxorubicin", "irinotecan",
                "liposomal irinotecan", "cytarabine", "vincristine", "fluorouracil",
                "ifosfamide", "methotrexate", "epirubicin"} & set(r["agents"]), text


@pytest.mark.parametrize("text, agents, alongside", [
    ("AC x4 Neulasta", AC_DRUGS, ["pegfilgrastim"]),
    ("dd AC Neulasta", AC_DRUGS, ["pegfilgrastim"]),
    ("AC x4 pegfilgrastim", AC_DRUGS, ["pegfilgrastim"]),
    ("AC x4 Zofran", AC_DRUGS, ["ondansetron"]),
    ("Dexamethasone AC x4", AC_DRUGS, ["dexamethasone"]),
    ("Ondansetron 8 mg PO AC", [], ["ondansetron"]), ("Capecitabine BID AC", ["capecitabine"], []),
    ("Omeprazole 20 mg PO PC", [], ["omeprazole"]), ("Ondansetron PRN", [], ["ondansetron"]),
    ("Letrozole daily HS", ["letrozole"], []), ("Docetaxel AC", ["docetaxel", *AC_DRUGS], []),
    ("AC 60/600 mg/m2 q2w x4", AC_DRUGS, []), ("ICE 5000/400/100", [
        "ifosfamide", "carboplatin", "etoposide"], []),
    ("Irinotecan (liposomal)", ["liposomal irinotecan"], []),
    ("Doxorubicin (liposomal)", ["pegylated liposomal doxorubicin"], []),
    ("(liposomal) doxorubicin", ["pegylated liposomal doxorubicin"], []),
    ("Irinotecan hydrochloride liposome", ["liposomal irinotecan"], []),
    ("Nivolumab/IPI", ["nivolumab", "ipilimumab"], []),
    ("Breast cancer (AC x4)", AC_DRUGS, []), ("Received chemo (AC)", AC_DRUGS, []),
    ("5−FU", ["fluorouracil"], []), ("5‒FU", ["fluorouracil"], []),
    ("Carboplatin−paclitaxel", ["carboplatin", "paclitaxel"], [])])
def test_what_round_3_reads(text, agents, alongside):
    r = drugs.read(text)
    assert (r["agents"], r["alongside"]) == (agents, alongside), text
    if text not in ("Breast cancer (AC x4)", "Received chemo (AC)"):
        assert r["rest"] == [], text


@pytest.mark.parametrize("text", ["Nivolumab, IPI: 3", "Nivolumab, IPI (3)",
                                  "Nivolumab, IPI: high-intermediate", "Nivolumab/IPI = 2"])
def test_a_score_after_a_partnered_alias_is_no_drug(text):
    assert drugs.read(text)["agents"] == ["nivolumab"], text


@pytest.mark.parametrize("text, drug", [
    ("177Lu-PSMA-617", "lutetium lu 177 vipivotide tetraxetan"),
    ("Lu-177 PSMA-617", "lutetium lu 177 vipivotide tetraxetan"),
    ("[177Lu]Lu-PSMA-617", "lutetium lu 177 vipivotide tetraxetan"),
    ("lutetium-177 PSMA-617", "lutetium lu 177 vipivotide tetraxetan"),
    ("Lu-PSMA", "lutetium lu 177 vipivotide tetraxetan"),
    ("Pluvicto", "lutetium lu 177 vipivotide tetraxetan"),
    ("177Lu-DOTATATE", "lutetium lu 177 dotatate"), ("Lu-177 dotatate", "lutetium lu 177 dotatate"),
    ("[177Lu]Lu-DOTATATE", "lutetium lu 177 dotatate"), ("Lutathera", "lutetium lu 177 dotatate"),
    ("lutetium-177 dotatate", "lutetium lu 177 dotatate")])
def test_a_radioligand_with_its_isotope_number_is_one_name(text, drug):
    r = drugs.read(text)
    assert (r["agents"], r["rest"]) == ([drug], []), text


def test_an_isotope_with_no_ligand_is_no_drug():
    r = drugs.read("Lu-177")
    assert (r["agents"], r["rest"]) == ([], ["Lu-177"])


def test_brackets_that_expand_an_acronym_still_refuse_it():
    for text in ("Mean arterial pressure (MAP)", "acromioclavicular (AC) joint",
                 "packed cell volume (PCV)"):
        assert drugs.read(text)["regimens"] == [], text


def test_new_lookups():
    assert drugs.known("Osimertinib") and drugs.known("TAGRISSO") and not drugs.known("FOLFOX")
    assert not drugs.known("aspirin") and not drugs.known(None)
    assert drugs.alias_of("Herceptin") == "trastuzumab" and drugs.alias_of("trastuzumab") is None
    assert drugs.regimen("folfox") == ("leucovorin", "fluorouracil", "oxaliplatin")
    assert drugs.regimen("FOLFUN") is None and drugs.regimen(3) is None
    for bad in (None, 5, b"AC", ["FOLFOX"]):
        assert drugs.read(bad) == {"agents": [], "alongside": [], "regimens": [], "aliases": {},
                                   "rest": []}


def test_the_data_holds_together():
    generics = drugs_data.GENERIC
    assert len(set(generics)) == len(generics) and all(g == _norm(g) for g in generics)
    assert len(generics) >= 200 and len(drugs_data.REGIMENS) >= 40
    for alias, generic in drugs_data.ALIASES.items():
        assert alias == _norm(alias) and len(alias) >= 3
        assert generic in generics and alias not in generics  # no alias is another's generic
    names = set(generics) | set(drugs_data.ALIASES)
    regimens = {k.lower() for k in drugs_data.REGIMENS}
    assert len(regimens) == len(drugs_data.REGIMENS) and not regimens & names
    compared = [drugs._canon(n) for n in names | regimens]  # a space or hyphen tells none apart
    assert len(set(compared)) == len(compared)
    assert set(drugs_data.ALONGSIDE) <= set(generics) and "ipi" not in drugs_data.ALIASES
    for parts in drugs_data.REGIMENS.values():
        assert set(parts) <= set(generics)
    for table in (drugs_data.CLASSES, drugs_data.HELD):
        for cls, members in table.items():
            assert set(members) <= set(generics) and drugs_data.DEFINITIONS[cls]
    assert set(drugs_data.DEFINITIONS) == set(drugs_data.CLASSES) | set(drugs_data.HELD)
    assert not set(drugs_data.CLASSES) & set(drugs_data.HELD)
    assert not set(drugs_data.NOT_DRUG_WORDS) & (names | regimens)
    # only AC is both a timing word and a name: the regimen where it stands alone
    assert set(drugs_data.TIMING) & (names | regimens) == {"ac"}
    for alias, (generic, partner) in drugs_data.PARTNERED_ALIASES.items():
        assert alias not in names | regimens and {generic, partner} <= set(generics)
    # no shape of a non-drug word swallows a name the list holds
    for p, _ in drugs_data.NOT_DRUG_SHAPES:
        assert not [n for n in names | regimens if re.fullmatch(p, n) and not n[0].isdigit()]
    assert set(drugs_data.BIOLOGIC) <= set(generics)


def _norm(name: str) -> str:
    return " ".join(name.lower().split())


def test_reading_a_long_text_with_every_kind_of_name_is_fast():
    text = ("Carboplatin AUC5 + Pemetrexed 500 mg/m2, Herceptin, FOLFOX, AC x4; notes. " * 2700)
    started = time.perf_counter()
    r = drugs.read(text[:200_000])
    assert time.perf_counter() - started < 2
    assert r["regimens"] == ["FOLFOX", "AC"] and r["rest"][0] == "notes"


@pytest.mark.parametrize("token", ["x ", "AC ", "Drugx ", "R-CHOP ", "and ", "7+3 "])
def test_reading_a_long_repeated_token_is_fast(token):
    text = (token * (200_000 // len(token) + 1))[:200_000]
    started = time.perf_counter()
    drugs.read(text)
    assert time.perf_counter() - started < 2, token
