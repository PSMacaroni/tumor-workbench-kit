"""Drug names found in text, their classes, and the treatments given on a day (synthetic)."""
import time

from tumorkit import drugs
from tumorkit.model import Entry, add_version, new_file

NOW = "2026-01-01T00:00:00+00:00"


def test_names_are_found_once_in_order_longest_first():
    text = ("Synthetic note. Started Letrozole and palbociclib; later TRASTUZUMAB\n deruxtecan, "
            "then letrozole again. Not a drug: letrozoleX, cisplatinum.")
    assert drugs.agents(text) == ["letrozole", "palbociclib", "trastuzumab deruxtecan"]
    assert drugs.agents("trastuzumab and nab-paclitaxel") == ["trastuzumab", "nab-paclitaxel"]
    assert drugs.agents("zoledronic   acid") == ["zoledronic acid"]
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
