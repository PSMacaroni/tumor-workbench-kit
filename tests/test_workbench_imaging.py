from dataclasses import replace

from tumorkit.model import OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import imaging

NOW = "2026-01-01T00:00:00+00:00"


def report(day, status, new_sites=(), name="CT chest, abdomen and pelvis"):
    read = {"status": status, "new_sites": list(new_sites), "set_aside": []}
    return Entry(kind="imaging", name=name, date=day, workbench="imaging",
                 details={"modality": "CT", "body_part": "chest abdomen pelvis",
                          "description": "staging CT", "text": "", "read": read, "header": None,
                          "attachment": None})


def scans(*reads):
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [report(d, s, n) for d, s, n in reads], "scans", now=NOW)


def test_progression_stated_in_the_newest_report_raises_an_alert():
    f = scans(("2026-01-10", "stable", ()), ("2026-04-10", "progression", ("liver",)),
              ("2026-07-10", "progression", ("Liver", "Bone")))
    [a] = imaging.WORKBENCH.alerts(f)
    assert a.consequence == 3 and a.threshold is None and a.evidence == OBSERVED
    assert a.opens == ("imaging", "e0003") and a.key == "img:progression"
    assert a.what == ("CT chest, abdomen and pelvis of 2026-07-10: the report states "
                      "progression; new sites named: liver, bone.")
    assert a.what in imaging.WORKBENCH.summary(f)["lines"]


def test_a_site_in_capitals_keeps_them():
    [a] = imaging.WORKBENCH.alerts(scans(("2026-07-10", "progression", ("CNS", "Bone"))))
    assert a.what.endswith("new sites named: CNS, bone.")


def test_a_later_response_clears_the_progression_alert():
    f = scans(("2026-04-10", "progression", ("liver",)), ("2026-07-10", "response", ()),
              ("2026-08-10", None, ()))
    assert imaging.WORKBENCH.alerts(f) == []
    assert "latest stated read: response" in imaging.WORKBENCH.summary(f)["headline"]


def test_a_study_says_how_many_lesion_measurements_it_carries():
    f = new_file("P-0001", "Example", "breast", now=NOW)
    lesions = [{"id": "T1", "role": "target", "mm": 20.0}, {"id": "B1", "role": "non-target"}]
    f = add_version(f, [Entry(kind="imaging", name="CT", date="2026-01-10", workbench="imaging",
                              details={"lesions": lesions}),
                        report("2026-02-10", "stable"),
                        Entry(kind="imaging", name="CT", date="2026-03-10", workbench="imaging",
                              details={})], "scans", now=NOW)
    odd = replace(f.entries[2], details={"lesions": "T1"})  # a hand-edited file
    f = replace(f, entries=(*f.entries[:2], odd))
    assert [s["lesions"] for s in imaging.studies(f)] == [2, 0, 0]
    assert [x.key for x in imaging.WORKBENCH.findings(f)] == ["img:e0002:read"]  # measurements
    # alone state no read


def test_each_stated_read_is_an_observed_finding():
    f = scans(("2026-01-10", "stable", ()), ("2026-04-10", None, ()))
    found = imaging.WORKBENCH.findings(f)
    assert [x.key for x in found] == ["img:e0001:read"]
    assert found[0].evidence == OBSERVED
    assert found[0].text == ("CT chest, abdomen and pelvis of 2026-01-10: the report states "
                             "stable disease.")
    assert imaging.WORKBENCH.alerts(f) == []
    assert [s["status"] for s in imaging.studies(f)] == ["stable", None]
