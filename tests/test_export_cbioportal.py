"""Patient files out as a cBioPortal study, and read back to the same entries."""

from dataclasses import replace

from tumorkit import export_cbioportal as export
from tumorkit.intake import cbioportal
from tumorkit.model import Entry, add_version, new_file
from tumorkit.store import Store

LICENSE = "CC0 1.0 (a synthetic example written by hand)"


def saved(tmp_path, files=None, license=LICENSE):
    store = Store(tmp_path)
    ids = cbioportal.save(cbioportal.read_study(files or cbioportal.EXAMPLE, license=license),
                          store, kind="synthetic")
    return [store.load(i) for i in ids]


def entries(patient_entries):
    """What an entry states, without where it came from; a MAF's counts of records, and of
    records not kept, are left out (the export writes only the variants kept)."""
    def same(e):
        details = {k: v for k, v in e.details.items()
                   if not (e.kind == "sequencing" and k in ("rejected", "counts"))}
        return (e.kind, e.name, e.result, e.date, e.end_date, repr(sorted(details.items())))
    return sorted(same(e) for e in patient_entries)


def test_the_round_trip_gives_the_same_entries_and_profile(tmp_path):
    files = saved(tmp_path)
    out = export.write(files, study_id="synthetic_round_trip", name="Round trip",
                       description="Synthetic files written back")
    notes = out[export.NOTES].decode()
    assert notes.startswith("Licenses") and "Refused" not in notes and "Id not" not in notes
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
    assert "type_of_cancer: breast\n" in meta
    assert f"description: Synthetic files. License: {LICENSE}\n" in meta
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


def test_an_undated_death_goes_out_as_deceased_and_comes_back_undated(tmp_path):
    files = dict(cbioportal.EXAMPLE)
    files["data_clinical_patient.txt"] = files["data_clinical_patient.txt"].replace(b"17.97",
                                                                                    b"NA")
    out = export.write(saved(tmp_path, files), study_id="s", name="s", description="")
    row = [ln for ln in out["data_clinical_patient.txt"].decode().splitlines()
           if ln.startswith("SYNTH-P2\t")][0]
    assert row.endswith("1:DECEASED\tNA")
    death = [e for r in cbioportal.read_study(out, license=LICENSE).patients["SYNTH-P2"]
             .results.values() for e in r.entries if e.details.get("type") == "death"]
    assert [e.date for e in death] == [None]


def test_the_licenses_travel_with_the_files(tmp_path):
    one = saved(tmp_path / "a")
    out = export.write(one, study_id="s", name="s", description="Synthetic.")
    assert f"description: Synthetic. License: {LICENSE}\n" in out["meta_study.txt"].decode()
    assert f"  {LICENSE}: P-0001, P-0002, P-0003" in out[export.NOTES].decode()
    second = dict(cbioportal.EXAMPLE)
    second["meta_study.txt"] = second["meta_study.txt"].replace(b"synthetic_mini_study",
                                                                b"another_study")
    other = [replace(f, id=f"Q-{k:04d}") for k, f in
             enumerate(saved(tmp_path / "b", second, "ODbL 1.0 (a made-up second study)"))]
    kit_made = add_version(new_file("P-0100", "Synthetic, made in the kit", "breast",
                                    kind="synthetic", dates="relative"),
                           [Entry(kind="event", name="Clinic review", date="2000-02-01")])
    out = export.write(one + other[:1] + [kit_made], study_id="s", name="s", description="x")
    notes = out[export.NOTES].decode()
    assert "Several licenses apply, or some files record none" in out["meta_study.txt"].decode()
    assert "  ODbL 1.0 (a made-up second study): Q-0000" in notes
    assert "  (none recorded): P-0100" in notes
    assert "Id not the study's own: Q-0000: written as PATIENT_ID Q-0000: its study_patient_id " \
           "SYNTH-P1 is taken by another patient or sample id" in notes
    assert "Id not the study's own: P-0100: written as PATIENT_ID P-0100: no study_patient_id" \
        in notes


def test_the_same_patient_twice_is_left_out_and_replaced_ids_are_said(tmp_path):
    files = saved(tmp_path)
    twin = replace(files[0], id="P-0050")
    sample = next(e for e in files[1].entries if e.kind == "sequencing")
    clash = add_version(files[1], [replace(sample, details={**sample.details, "sample":
                                                            "SYNTH-P1-T1"})])
    out = export.write([files[0], twin, clash], study_id="s", name="s", description="")
    notes = out[export.NOTES].decode()
    assert "Refused: P-0050: the same patient as P-0001 (SYNTH-P1 of synthetic_mini_study): " \
           "left out" in notes
    assert "Id not the study's own: P-0002: sample 'SYNTH-P1-T1' written as SYNTH-P2-S" in notes
    assert out["data_clinical_patient.txt"].decode().count("SYNTH-P1\t") == 1


def test_files_with_no_study_id_are_never_the_same_patient(tmp_path):
    files = {k: v for k, v in cbioportal.EXAMPLE.items() if k != "meta_study.txt"}
    store = Store(tmp_path)
    for _ in range(2):
        cbioportal.save(cbioportal.read_study(files, license=LICENSE, cancer="breast"), store,
                        kind="synthetic")
    out = export.write([store.load(i) for i in store.ids()], study_id="s", name="s",
                       description="")
    notes = out[export.NOTES].decode()
    assert "the same patient as" not in notes
    assert "Id not the study's own: P-0004: written as PATIENT_ID P-0004: its study_patient_id " \
           "SYNTH-P1 is taken by another patient or sample id" in notes


def test_the_reasons_for_a_replaced_id_say_what_took_it(tmp_path):
    kit_made = add_version(new_file("P-0100", "Synthetic, made in the kit", "breast",
                                    kind="synthetic", dates="relative"),
                           [Entry(kind="sequencing", name="no sample name", date="2000-01-10",
                                  details={"variants": [{"gene": "TP53", "change": "p.R175H"}]})])
    copy = replace(saved(tmp_path)[0], id="P-0101")
    copy = replace(copy, versions=copy.versions[:1] + (replace(
        copy.versions[1], profile={**copy.versions[1].profile, "study_patient_id": "P-0100"}),)
        + copy.versions[2:])
    notes = export.write([kit_made, copy], study_id="s", name="s",
                         description="")[export.NOTES].decode()
    assert "P-0100: a sample written as P-0100-S1: no sample name" in notes
    assert "P-0101: written as PATIENT_ID P-0101: its study_patient_id P-0100 is taken by " \
           "another patient or sample id" in notes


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
