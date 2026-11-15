from tumorkit.model import OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import imaging

NOW = "2026-01-01T00:00:00+00:00"


def report(day, status, new_sites=()):
    read = {"status": status, "new_sites": list(new_sites), "set_aside": []}
    return Entry(kind="imaging", name="CT chest abdomen pelvis", date=day, workbench="imaging",
                 details={"modality": "CT", "body_part": "chest abdomen pelvis",
                          "description": "staging CT", "text": "", "read": read, "header": None,
                          "attachment": None})


def scans(*reads):
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [report(d, s, n) for d, s, n in reads], "scans", now=NOW)


def test_progression_stated_in_the_newest_report_raises_an_alert():
    f = scans(("2026-01-10", "stable", ()), ("2026-04-10", "progression", ("liver",)),
              ("2026-07-10", "progression", ("liver", "bone")))
    [a] = imaging.WORKBENCH.alerts(f)
    assert a.consequence == 3 and a.threshold is None and a.evidence == OBSERVED
    assert a.opens == ("imaging", "e0003") and "bone" in a.what


def test_each_stated_read_is_an_observed_finding():
    f = scans(("2026-01-10", "response", ()), ("2026-04-10", None, ()))
    found = imaging.WORKBENCH.findings(f)
    assert [x.key for x in found] == ["img:e0001:read"]
    assert found[0].evidence == OBSERVED and "the report states response" in found[0].text
    assert imaging.WORKBENCH.alerts(f) == []
    assert [s["status"] for s in imaging.studies(f)] == ["response", None]
