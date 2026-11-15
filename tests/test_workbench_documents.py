from tumorkit.model import OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import documents

NOW = "2026-01-01T00:00:00+00:00"


def doc(title, day, facts, kind="pathology"):
    return Entry(kind=kind, name=title, date=day, workbench="documents", result="",
                 details={"doc_type": title, "text": " ".join(s for _, _, s in facts),
                          "facts": [{"name": n, "value": v, "sentence": s} for n, v, s in facts],
                          "pages": 1, "attachment": None, "queued_reason": ""})


def two_reports():
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [
        doc("pathology review", "2026-02-03", [("grade", "3", "Histologic grade 3.")]),
        doc("core biopsy report", "2026-01-12", [("grade", "2", "Grade 2 of 3."),
                                                 ("tumor size", "18 mm", "Tumor size 18 mm.")]),
    ], "two reports", now=NOW)


def test_two_documents_that_disagree_are_a_conflict():
    f = two_reports()
    [c] = documents.conflicts(f)
    assert c["name"] == "grade" and [v["value"] for v in c["values"]] == ["2", "3"]
    keys = [x.key for x in documents.WORKBENCH.findings(f)]
    assert "doc:grade:conflict" in keys
    [a] = documents.WORKBENCH.alerts(f)
    assert a.consequence == 1 and a.threshold is None and a.evidence == OBSERVED
    assert a.opens == ("documents", "e0001")


def test_a_fact_comes_from_the_newest_document_that_states_it():
    found = {x.key: x for x in documents.WORKBENCH.findings(two_reports())}
    assert found["doc:grade"].detail["value"] == "3" and found["doc:grade"].entry_ids == ("e0001",)
    assert found["doc:tumor size"].entry_ids == ("e0002",)
    assert [x["date"] for x in documents.facts(two_reports())] == [
        "2026-01-12", "2026-01-12", "2026-02-03"]


def test_documents_that_agree_are_no_conflict():
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        doc("a", "2026-01-12", [("grade", "2", "Grade 2.")]),
        doc("b", "2026-02-12", [("grade", "2", "Grade 2.")], kind="document")], "v", now=NOW)
    assert documents.conflicts(f) == [] and documents.WORKBENCH.alerts(f) == []
