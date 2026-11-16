from tumorkit import overview, workbench
from tumorkit.model import Entry, add_version, new_file

NOW = "2026-01-01T00:00:00+00:00"


def lab(day, v):
    return Entry(kind="lab", name="CA 15-3", date=day, workbench="labs", result=f"{v} U/mL",
                 details={"analyte": "CA 15-3", "value": v, "unit": "U/mL", "low": None,
                          "high": 30.0, "ref_source": "the lab report", "ref_cite": "",
                          "known": True, "reported": f"{v} U/mL"})


def seq(name, day, genes, panel):
    variants = [{"gene": g, "change": c, "consequence": "missense", "vaf": None, "alt": None,
                 "depth": None} for g, c in genes]
    return Entry(kind="sequencing", name=name, date=day, workbench="sequencing",
                 details={"sample": name, "assay": "panel", "panel": panel,
                          "variants": variants, "rejected": 0})


def doc(day, grade):
    return Entry(kind="pathology", name="pathology report", date=day, workbench="documents",
                 details={"doc_type": "pathology report", "text": f"Grade {grade}.",
                          "facts": [{"name": "grade", "value": grade,
                                     "sentence": f"Grade {grade}."}],
                          "pages": 1, "attachment": None, "queued_reason": ""})


def scan(day, status):
    return Entry(kind="imaging", name="CT", date=day, workbench="imaging",
                 details={"modality": "CT", "body_part": "chest", "description": "", "text": "",
                          "read": {"status": status, "new_sites": [], "set_aside": []},
                          "header": None, "attachment": None})


def busy_file():
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [
        lab("2026-01-05", 28), lab("2026-02-05", 44),
        seq("S1", "2026-01-10", [("PIK3CA", "p.H1047R")], ["PIK3CA"]),
        seq("S2", "2026-06-10", [("PIK3CA", "p.H1047R"), ("ESR1", "p.Y537S")], None),
        doc("2026-01-12", "2"), doc("2026-02-03", "3"),
        scan("2026-07-10", "progression")], "everything", now=NOW)


def test_queue_orders_by_consequence_times_trust():
    q = overview.queue(busy_file())
    assert [a.opens[0] for a in q] == ["imaging", "labs", "documents", "sequencing"]
    # 3 x weak (0.9) comes after 1 x strong (1.0)
    assert [round(a.priority, 2) for a in q] == [1.8, 1.2, 1.0, 0.9]
    assert "placeholder" in overview.QUEUE_ORDER


def test_equal_priorities_put_the_newest_first():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("2026-01-12", "2"), doc("2026-02-03", "3"), scan("2026-07-10", "progression"),
        seq("S1", "2026-01-10", [], None),
        seq("S2", "2026-08-10", [("ESR1", "p.Y537S")], None)], "v", now=NOW)
    q = overview.queue(f)
    assert [a.opens[0] for a in q[:2]] == ["sequencing", "imaging"]   # both 3 x moderate


def test_cards_have_one_card_per_registered_workbench():
    cards = overview.cards(busy_file())
    assert [c["key"] for c in cards] == list(workbench.WORKBENCHES)
    assert all(set(c) == {"key", "title", "status", "headline", "lines", "count"} for c in cards)
    counts = {c["key"]: c["count"] for c in cards}
    assert [counts[k] for k in ("labs", "sequencing", "documents", "imaging")] == [2, 2, 2, 1]
    assert all(c["headline"] for c in cards)


def test_an_empty_file_has_cards_and_no_queue():
    f = new_file("P-0001", "x", "colorectal", now=NOW)
    assert overview.queue(f) == [] and len(overview.cards(f)) == len(workbench.WORKBENCHES)
