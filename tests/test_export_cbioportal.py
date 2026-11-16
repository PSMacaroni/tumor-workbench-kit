"""Patient files out as a cBioPortal study, and read back to the same entries."""

from tumorkit import export_cbioportal as export
from tumorkit.intake import cbioportal
from tumorkit.model import Entry, add_version, new_file
from tumorkit.store import Store

LICENSE = "CC0 1.0 (a synthetic example written by hand)"


def saved(tmp_path):
    store = Store(tmp_path)
    ids = cbioportal.save(cbioportal.read_study(cbioportal.EXAMPLE, license=LICENSE), store)
    return [store.load(i) for i in ids]


def entries(patient_entries):
    """What an entry states, without where it came from; a MAF's count of records not kept is
    left out (the export writes only the variants kept)."""
    def same(e):
        details = {k: v for k, v in e.details.items()
                   if not (e.kind == "sequencing" and k == "rejected")}
        return (e.kind, e.name, e.result, e.date, e.end_date, repr(sorted(details.items())))
    return sorted(same(e) for e in patient_entries)


def test_the_round_trip_gives_the_same_entries_and_profile(tmp_path):
    files = saved(tmp_path)
    out = export.write(files, study_id="synthetic_round_trip", name="Round trip",
                       description="Synthetic files written back")
    assert export.NOTES not in out
    back = cbioportal.read_study(out, license=LICENSE)
    assert not back.unusable and back.rejected == [] and back.cancer == "breast"
    assert list(back.patients) == ["SYNTH-P1", "SYNTH-P2", "SYNTH-P3"]
    for f in files:
        p = back.patients[f.profile["study_patient_id"]]
        assert entries(f.entries) == entries(e for r in p.results.values() for e in r.entries)
        assert p.rejected == []
        assert p.profile == {k: v for k, v in f.profile.items()
                             if k not in ("study_patient_id", "license", "study")}


def test_the_files_follow_cbioportals_format(tmp_path):
    out = export.write(saved(tmp_path), study_id="synthetic_round_trip", name="Round trip",
                       description="Synthetic\nfiles")
    meta = out["meta_study.txt"].decode()
    assert "type_of_cancer: breast\n" in meta and "description: Synthetic files\n" in meta
    patient = out["data_clinical_patient.txt"].decode().splitlines()
    assert [ln[0] for ln in patient[:4]] == ["#"] * 4 and patient[4].startswith("PATIENT_ID\t")
    assert "SYNTH-P2\tfemale\t61\tStage IV" in patient[6] and "1:DECEASED\t17.97" in patient[6]
    assert "datatype: TIMELINE" in out["meta_timeline_treatment.txt"].decode()
    treatment = out["data_timeline_treatment.txt"].decode().splitlines()
    assert treatment[0].startswith("PATIENT_ID\tSTART_DATE\tSTOP_DATE\tEVENT_TYPE\t")
    assert "SYNTH-P1\t20\t140\tTREATMENT\tPaclitaxel" in treatment[1]
    maf = out["data_mutations.txt"].decode().splitlines()
    assert maf[0].startswith("Hugo_Symbol\tVariant_Classification\tTumor_Sample_Barcode")
    assert "case_list_ids: SYNTH-P1-T1\tSYNTH-P2-T2\tSYNTH-P2-T1" in \
        out["case_lists/cases_sequenced.txt"].decode()


def test_days_count_from_the_diagnosis_of_a_calendar_file():
    f = new_file("P-0009", "Synthetic calendar file", "breast", kind="synthetic")
    f = add_version(f, [Entry(kind="event", name="Diagnosis", date="2026-03-01",
                              details={"type": "diagnosis"}),
                        Entry(kind="treatment", name="Paclitaxel", date="2026-03-11",
                              details={"drugs": ["paclitaxel"], "line": 1}),
                        Entry(kind="document", name="Letter", details={"text": "synthetic"})])
    out = export.write([f], study_id="cal", name="Calendar", description="")
    rows = out["data_timeline_treatment.txt"].decode().splitlines()
    assert rows[1].split("\t")[:4] == ["P-0009", "10", "", "TREATMENT"]
    assert "Not written: P-0009: document 1" in out[export.NOTES].decode()


def test_local_files_and_calendar_files_without_a_diagnosis_are_refused():
    local = add_version(new_file("P-0001", "Local", "breast"),
                        [Entry(kind="event", name="Diagnosis", date="2026-01-01",
                               details={"type": "diagnosis"})])
    undated = new_file("P-0002", "Public, calendar", "breast", kind="public")
    out = export.write([local, undated, "not a file"], study_id="x", name="x", description="x")
    notes = out[export.NOTES].decode()
    assert "Refused: P-0001: a local file; the kit does not de-identify" in notes
    assert "Refused: P-0002: calendar dates and no diagnosis event" in notes
    assert "Refused: item 3: not a patient file" in notes
    assert "PATIENT_ID" in out["data_clinical_patient.txt"].decode()
    assert "P-0001" not in out["data_clinical_patient.txt"].decode()
    assert export.write([], study_id="bad id!", name="", description="") == {
        export.NOTES: b"Refused: the study id 'bad id!' is not letters, digits, dot, dash and "
                      b"underscore (at most 64)\n"}
