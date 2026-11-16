import base64
import json

from tumorkit.intake import fhir, ingest
from tumorkit.model import new_file
from tumorkit.store import Store

# synthetic: every name, number and address below is made up
BUNDLE = {"resourceType": "Bundle", "entry": [
    {"resource": {"resourceType": "Patient", "id": "MRN-778812",
                  "name": [{"family": "Okonkwo", "given": ["Adaeze"]}],
                  "identifier": [{"value": "MRN-778812"}], "telecom": [{"value": "555-0142"}],
                  "address": [{"line": ["12 Harbour Road"]}], "gender": "female",
                  "birthDate": "1961-07-23"}},
    {"resource": {"resourceType": "Condition",
                  "code": {"text": "Adenocarcinoma of the sigmoid colon"},
                  "stage": [{"summary": {"text": "Stage III"}}], "onsetDateTime": "2025-11-02"}},
    {"resource": {"resourceType": "Observation", "code": {"text": "CEA"},
                  "effectiveDateTime": "2026-01-05T08:30:00Z",
                  "valueQuantity": {"value": 6.2, "unit": "ng/mL"},
                  "referenceRange": [{"high": {"value": 5}}]}},
    {"resource": {"resourceType": "Observation", "code": {"text": "Blood group"},
                  "valueString": "A positive"}},
    {"resource": {"resourceType": "MedicationStatement",
                  "medicationCodeableConcept": {"text": "FOLFOX"},
                  "effectivePeriod": {"start": "2025-12-01", "end": "2026-05-15"}}},
    {"resource": {"resourceType": "Coverage", "id": "x"}}]}


def read(resource_or_bundle, **kw):
    return fhir.read(json.dumps(resource_or_bundle).encode(), **kw)


def test_fhir_reads_the_clinical_content():
    r = read(BUNDLE)
    assert r.profile == {"sex": "female", "birth_year": 1961,
                         "diagnosis": "Adenocarcinoma of the sigmoid colon", "stage": "Stage III"}
    assert sorted(e.kind for e in r.entries) == ["event", "lab", "treatment"]
    assert {x.reason for x in r.rejected} >= {"resource type not read yet"}
    assert len(r.rejected) == 2


def test_fhir_never_keeps_an_identifier(tmp_path):
    s = Store(tmp_path)
    f = s.new("From FHIR", "colorectal")
    g, _ = ingest(f, read(BUNDLE), "FHIR bundle")
    s.save(g)
    saved = (tmp_path / f"{g.id}.json").read_text()
    for secret in ("Okonkwo", "Adaeze", "MRN-778812", "555-0142", "Harbour", "1961-07-23"):
        assert secret not in saved


def test_entries_name_the_resource_type_and_refusals_its_position():
    r = read(BUNDLE)
    lab = next(e for e in r.entries if e.kind == "lab")
    assert (lab.name, lab.date, lab.details["value"], lab.details["high"]) == (
        "CEA", "2026-01-05", 6.2, 5.0)
    treatment = next(e for e in r.entries if e.kind == "treatment")
    assert (treatment.name, treatment.date, treatment.end_date) == (
        "FOLFOX", "2025-12-01", "2026-05-15")
    assert {e.source for e in r.entries} == {
        "FHIR Condition", "FHIR Observation", "FHIR MedicationStatement"}
    assert [x.what for x in r.rejected] == ["Observation 4", "Coverage 6"]
    assert "numeric" in r.rejected[0].reason


def test_one_resource_and_the_other_readable_types():
    text = base64.b64encode(b"Synthetic example. No residual tumour.").decode()
    report = {"resourceType": "DiagnosticReport", "code": {"coding": [{"display": "Pathology"}]},
              "effectiveDateTime": "2026-02-01", "conclusion": "Margins clear.",
              "presentedForm": [{"contentType": "text/plain", "data": text}]}
    e = read(report).entries[0]
    assert (e.kind, e.workbench, e.name) == ("document", "documents", "Pathology")
    assert "Margins clear." in e.details["text"] and "No residual" in e.details["text"]
    study = {"resourceType": "ImagingStudy", "started": "2026-02-14T09:00:00Z",
             "description": "CT abdomen", "series": [{"modality": {"code": "CT"}}]}
    e = read(study).entries[0]
    assert (e.kind, e.date, e.details["modality"], e.details["description"]) == (
        "imaging", "2026-02-14", "CT", "CT abdomen")
    surgery = {"resourceType": "Procedure", "code": {"text": "Sigmoid colectomy"},
               "performedDateTime": "2025-11-20"}
    assert [(e.kind, e.name, e.date) for e in read(surgery).entries] == [
        ("procedure", "Sigmoid colectomy", "2025-11-20")]


def test_a_year_only_date_gives_an_undated_entry_and_a_note():
    r = read({"resourceType": "Condition", "code": {"text": "Synthetic diagnosis"},
              "onsetDateTime": "2025"})
    assert r.entries[0].date is None and r.notes and "2025" in r.notes[0]


def test_a_treatment_that_ends_before_it_starts_is_refused():
    r = read({"resourceType": "MedicationRequest", "medicationCodeableConcept": {"text": "X"},
              "effectivePeriod": {"start": "2026-03-01", "end": "2026-01-01"}})
    assert r.entries == [] and "before" in r.rejected[0].reason


def test_a_relative_file_refuses_calendar_dates():
    r = read(BUNDLE, file=new_file("T-1", "r", "colorectal", dates="relative"))
    assert r.entries == [] and r.profile["stage"] == "Stage III"
    assert sum("start point" in x.reason for x in r.rejected) == 3


def test_the_example_reads_cleanly():
    r = fhir.read(fhir.ADAPTER.example)
    assert r.entries and r.rejected == []
    assert fhir.ADAPTER.accepts("x.json", fhir.ADAPTER.example)
    first = next(iter(json.loads(fhir.ADAPTER.example)))
    assert first == "meta" and "Synthetic" in json.dumps(json.loads(fhir.ADAPTER.example)[first])


def test_wrong_typed_and_out_of_range_fields_never_raise():
    resources = [
        {"resourceType": "DiagnosticReport", "conclusion": "Synthetic.", "presentedForm": 5},
        {"resourceType": "DiagnosticReport", "presentedForm": "abc"},
        {"resourceType": "Condition", "code": [], "stage": "x"},
        {"resourceType": "Observation", "code": {"text": "Synthetic marker"},
         "valueQuantity": {"value": 10 ** 400}},
        {"resourceType": "Observation", "code": {"text": "Synthetic marker"},
         "valueQuantity": {"value": 3.0}, "referenceRange": [{"high": {"value": float("nan")},
                                                              "low": {"value": 10 ** 400}}]},
        {"resourceType": "Observation", "code": {"text": "Synthetic marker"},
         "valueQuantity": {"value": 7.77}},
        {"resourceType": "x" * 50}, {"resourceType": "Bad <type>"}]
    text = json.dumps({"resourceType": "Bundle", "entry": [{"resource": r} for r in resources]})
    r = fhir.read(text.replace("7.77", "1e400").encode())  # 1e400 parses as infinity
    assert [x.what for x in r.rejected] == ["DiagnosticReport 2", "Observation 4",
                                            "Observation 6", "resource 7", "resource 8"]
    report, condition, lab = r.entries
    assert report.details["text"] == "Synthetic." and condition.name == "Condition"
    assert (lab.details["value"], lab.details["low"], lab.details["high"]) == (3.0, None, None)
    assert r.profile == {}
    assert r.notes == ["Observation 5: the record's own reference range for Synthetic marker "
                       "could not be read (expected low and high values that are numbers)"]


def test_a_misshapen_reference_range_is_noted():
    lab = {"resourceType": "Observation", "code": {"text": "Synthetic marker"},
           "valueQuantity": {"value": 3.0}}
    for ranges in ([{"low": 5}], "x", [5], [{"high": {"value": "5"}}]):
        r = read({**lab, "referenceRange": ranges})
        assert r.entries[0].details["high"] is None and len(r.notes) == 1, ranges
        assert "reference range for Synthetic marker" in r.notes[0]
    for fine in ([], [{"high": {"value": 5}}], [{"text": "below 5"}]):
        assert read({**lab, "referenceRange": fine}).notes == [], fine


def test_a_report_yields_the_facts_a_document_would():
    report = {"resourceType": "DiagnosticReport", "conclusion": "Nottingham grade 2."}
    r = read(report, file=new_file("P-1", "c", "breast"))
    assert any(f["name"] == "Grade" for f in r.entries[0].details["facts"])


def test_the_profile_comes_from_the_first_staged_condition():
    bundle = {"resourceType": "Bundle", "entry": [
        {"resource": {"resourceType": "Condition", "code": {"text": "Synthetic comorbidity"}}},
        {"resource": {"resourceType": "Condition", "code": {"text": "Synthetic cancer"},
                      "stage": [{"summary": {"text": "Stage II"}}]}},
        {"resource": {"resourceType": "Condition", "code": {"text": "Synthetic later"},
                      "stage": [{"summary": {"text": "Stage IV"}}]}}]}
    r = read(bundle)
    assert r.profile == {"diagnosis": "Synthetic cancer", "stage": "Stage II"}
    assert len(r.entries) == 3 and any("Condition 2" in n for n in r.notes)
    assert read(bundle["entry"][0]["resource"]).profile == {"diagnosis": "Synthetic comorbidity"}


def test_a_medication_reference_is_refused_with_the_reason():
    r = read({"resourceType": "MedicationAdministration",
              "medicationReference": {"reference": "Medication/1"}})
    assert r.rejected[0].reason == ("no medicationCodeableConcept; medicationReference is not "
                                    "read yet")
