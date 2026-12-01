"""cBioPortal study files in: a hand-written synthetic mini-study (cbioportal.EXAMPLE, three made-up
patients) and broken copies of it."""

import time

import pytest

from tumorkit import intake, outcomes
from tumorkit.intake import MAX_BYTES, cbioportal
from tumorkit.model import show_date
from tumorkit.store import Store

LICENSE = "CC0 1.0 (a synthetic example written by hand)"


def study(**changes):
    files = dict(cbioportal.EXAMPLE)
    for name, data in changes.items():
        name = name.replace("__", ".")
        if data is None:
            files.pop(name, None)
        else:
            files[name] = data
    return cbioportal.read_study(files, license=LICENSE)


def by_kind(p):
    return {k: [e for e in r.entries] for k, r in p.results.items()}


def test_no_license_reads_nothing_and_says_why():
    for terms in ("", "   ", None, 5):
        s = cbioportal.read_study(cbioportal.EXAMPLE, license=terms)
        assert s.patients == {} and "no license" in s.unusable


def test_the_study_its_patients_and_what_is_not_read():
    s = study()
    assert not s.unusable and s.study_id == "synthetic_mini_study" and s.cancer == "breast"
    assert list(s.patients) == ["SYNTH-P1", "SYNTH-P2", "SYNTH-P3"]
    notes = "\n".join(s.notes)
    assert "not read yet: data_cna.txt (copy number" in notes
    assert "columns not read: SYNTHETIC_NOTE" in notes
    assert s.rejected == []


def test_the_commented_header_rows_are_not_patients():
    s = study()
    assert not any(pid.startswith("#") for pid in s.patients)
    bare = cbioportal.EXAMPLE["data_clinical_patient.txt"].split(b"\n", 4)[4]
    s = study(data_clinical_patient__txt=bare)
    assert "SYNTH-P1" in s.patients
    assert any("0 '#' header rows where cBioPortal's format has four" in n for n in s.notes)


def test_profile_fields_and_typed_events():
    s = study()
    p1, p2, p3 = (s.patients[k] for k in ("SYNTH-P1", "SYNTH-P2", "SYNTH-P3"))
    assert p1.profile == {"sex": "female", "age_at_diagnosis": 54, "stage": "Stage IIA",
                          "diagnosis": "Invasive ductal carcinoma (synthetic)",
                          "vital_status": "living"}
    assert p3.profile == {"sex": "male", "diagnosis": "Invasive ductal carcinoma (synthetic)",
                          "vital_status": "living"}  # NA and [Not Available] state nothing
    events = {e.details.get("type"): e for e in p2.results["clinical"].entries}
    assert set(events) == {"diagnosis", "death"}
    assert events["diagnosis"].date == "2000-01-01"
    assert events["death"].date == "2001-07-01"  # 17.97 months of 30.4375 days: day 547
    timeline = p2.results["timeline"].entries
    assert [e.details.get("type") for e in timeline if e.kind == "event"] == ["progression"]
    review = [e for e in p3.results["timeline"].entries if e.name == "Clinic review"][0]
    assert "type" not in review.details  # only an exact event type is read as one


def test_entries_per_kind_and_their_fields():
    p1 = study().patients["SYNTH-P1"]
    t = {(e.kind, e.name): e for e in p1.results["timeline"].entries}
    chemo = t[("treatment", "Paclitaxel")]
    assert chemo.details == {"intent": "", "note": "TREATMENT_TYPE: Medical Therapy; SUBTYPE: "
                             "Chemo", "drugs": ["Paclitaxel"]}
    assert (chemo.date, chemo.end_date) == ("2000-01-21", "2000-05-20")
    labs = [e for e in p1.results["timeline"].entries if e.kind == "lab"]
    assert [(e.details["value"], e.details["unit"]) for e in labs] == [(44, "U/mL"), (28, "U/mL")]
    scan = t[("imaging", "CT chest abdomen pelvis")]
    assert scan.details["modality"] == "CT" and scan.result == "No distant disease"
    assert ("procedure", "Lumpectomy") in t and ("procedure", "Specimen") in t
    (seq,) = p1.results["mutations"].entries
    assert seq.name == "SYNTH-P1-T1" and seq.date == "2000-01-04"  # dated by its SPECIMEN row
    assert seq.details["site"] == "Breast" and seq.details["sample_type"] == "tissue"
    assert seq.details["variants"][0] == {"gene": "PIK3CA", "change": "p.H1047R",
                                          "consequence": "Missense_Mutation", "vaf": 0.25,
                                          "alt": 40, "depth": 160}  # t_depth = ref + alt
    assert [r.what for r in p1.results["mutations"].rejected] == ["data_mutations.txt row 4"]


def test_one_sequencing_entry_per_sample_and_sequencing_rows_date_them():
    p2 = study().patients["SYNTH-P2"]
    seqs = {e.name: e for e in p2.results["mutations"].entries}
    assert set(seqs) == {"SYNTH-P2-T1", "SYNTH-P2-T2"}
    assert seqs["SYNTH-P2-T1"].date is None and "sample_type" not in seqs["SYNTH-P2-T1"].details
    assert seqs["SYNTH-P2-T2"].date == "2000-07-09" and seqs["SYNTH-P2-T2"].details["site"] == \
        "Liver"
    assert not any(e.name == "Sequencing" for e in p2.results["timeline"].entries)


def test_rows_for_unknown_patients_and_samples_and_bad_days_are_refused():
    tl = cbioportal.EXAMPLE["data_timeline_events.txt"] + (
        b"SYNTH-NOBODY\t5\t\tSTATUS\tSeen\t\t\t\t\n"
        b"SYNTH-P1\tsoon\t\tSTATUS\tSeen\t\t\t\t\n"
        b"SYNTH-P1\t12.5\t\tSTATUS\tSeen\t\t\t\t\n"
        b"SYNTH-P1\t50\t40\tSTATUS\tSeen\t\t\t\t\n")
    maf = cbioportal.EXAMPLE["data_mutations.txt"] + (
        b"KRAS\tMissense_Mutation\tSYNTH-NOSAMPLE\tp.G12D\t10\t5\n")
    s = study(data_timeline_events__txt=tl, data_mutations__txt=maf)
    whats = {r.what: r.reason for r in s.rejected}
    assert "is not in the clinical files" in whats["data_timeline_events.txt row 7"]
    assert "is not in the sample file" in whats["data_mutations.txt row 7"]
    bad = {r.what: r.reason for r in s.patients["SYNTH-P1"].rejected}
    assert "not a whole number of days" in bad["data_timeline_events.txt row 8"]
    assert "not a whole number of days" in bad["data_timeline_events.txt row 9"]
    assert "before START_DATE" in bad["data_timeline_events.txt row 10"]


def test_bad_clinical_values_are_refused_with_the_row():
    patient = cbioportal.EXAMPLE["data_clinical_patient.txt"].replace(b"\t54\t", b"\tinf\t")
    patient = patient.replace(b"1:DECEASED\t17.97", b"1:DECEASED\tsoon")
    patient += b"SYNTH-P1\tFemale\t50\tStage I\t0:LIVING\t1\tagain\n"
    s = study(data_clinical_patient__txt=patient)
    r1 = {r.what: r.reason for r in s.patients["SYNTH-P1"].rejected}
    assert "AGE 'inf' is not an age" in r1["data_clinical_patient.txt row 6"]
    assert "repeats row 6" in r1["data_clinical_patient.txt row 9"]
    r2 = {r.what: r.reason for r in s.patients["SYNTH-P2"].rejected}
    assert "OS_MONTHS 'soon'" in r2["data_clinical_patient.txt row 7"]
    assert s.patients["SYNTH-P2"].profile["vital_status"] == "deceased"


def test_labs_without_a_unit_or_a_number_are_refused():
    labs = (b"PATIENT_ID\tSTART_DATE\tSTOP_DATE\tEVENT_TYPE\tTEST\tRESULT\n"
            b"SYNTH-P1\t10\t\tLAB_TEST\tCA 15-3\t44\nSYNTH-P1\t11\t\tLAB_TEST\tCA 15-3\tPositive\n"
            b"SYNTH-P1\t12\t\tLAB_TEST\tCA 15-3\t6,500\n")
    rejected = study(data_timeline_labs__txt=labs).patients["SYNTH-P1"].rejected
    reasons = [r.reason for r in rejected if r.what.startswith("data_timeline_labs")]
    assert len(reasons) == 3 and "unit" in reasons[0] and "finite" in reasons[1]


def test_a_missing_meta_file_leaves_its_data_file_unread():
    s = study(meta_timeline_labs__txt=None)
    assert not any(e.kind == "lab" for p in s.patients.values()
                   for r in p.results.values() for e in r.entries)
    assert any("not read: data_timeline_labs.txt (no meta file names them" in n for n in s.notes)
    s = study(meta_study__txt=None)
    assert "no meta_study.txt" in "\n".join(s.notes)
    assert "say which cancer" in s.unusable and s.patients
    rest = {k: v for k, v in cbioportal.EXAMPLE.items() if k != "meta_study.txt"}
    s = cbioportal.read_study(rest, license=LICENSE, cancer="Breast")
    assert not s.unusable and s.cancer == "breast"
    s = study(data_timeline_labs__txt=None)
    assert any("names data_timeline_labs.txt, which is not among the files" in n for n in s.notes)


def test_oversized_empty_and_wrong_files_are_refused_not_raised():
    s = study(data_mutations__txt=b"x" * (MAX_BYTES + 1), data_timeline_labs__txt=b"",
              data_timeline_imaging__txt="not bytes")
    reasons = {r.what: r.reason for r in s.rejected}
    assert "too large" in reasons["data_mutations.txt"]
    assert "empty" in reasons["data_timeline_labs.txt"]
    assert "bytes" in reasons["data_timeline_imaging.txt"]
    assert not s.unusable and s.patients  # the rest of the study still reads
    s = study(data_clinical_patient__txt=b"\x89PNG\r\n", data_clinical_sample__txt=b"%PDF-1.4")
    assert "no patient found" in s.unusable
    assert "no PATIENT_ID" in {r.what: r.reason for r in s.rejected}["data_clinical_patient.txt"]
    for files in ({}, None, {"a.txt": b"hello"}, {5: b"x"}):
        s = cbioportal.read_study(files, license=LICENSE)
        assert s.unusable and s.patients == {}


def test_a_long_line_reads_quickly():
    long = cbioportal.EXAMPLE["data_timeline_events.txt"] + b"SYNTH-P1\t5\t\tSTATUS\t" + \
        b" " * 200_000 + b"x\t\t\t\t\n"  # nine cells, as the header has
    start = time.monotonic()
    s = study(data_timeline_events__txt=long)
    assert time.monotonic() - start < 5
    assert s.rejected == []
    assert not any(r.what.startswith("data_timeline_events") for r in
                   s.patients["SYNTH-P1"].rejected)  # read, not refused
    assert [e.date for e in s.patients["SYNTH-P1"].results["timeline"].entries
            if e.name == "x"] == ["2000-01-06"]


def test_a_study_with_no_id_recognises_no_earlier_patient(tmp_path):
    files = {k: v for k, v in cbioportal.EXAMPLE.items() if k != "meta_study.txt"}
    store = Store(tmp_path)
    for _ in range(2):
        s = cbioportal.read_study(files, license=LICENSE, cancer="breast")
        assert s.study_id == "" and cbioportal.already(s, store) == {}
        assert len(cbioportal.save(s, store, kind="synthetic")) == 3
        assert cbioportal.NO_STUDY_ID in s.saved
    assert len(store.ids()) == 6  # two sets: the second import cannot be recognised


def test_every_entry_of_a_file_keeps_the_full_file_name_as_its_source(tmp_path):
    name = "data_clinical_patient_with_a_rather_long_name_for_this_test.txt"
    meta = cbioportal.EXAMPLE["meta_clinical_patient.txt"].replace(
        b"data_clinical_patient.txt", name.encode())
    patient = cbioportal.EXAMPLE["data_clinical_patient.txt"].replace(b"\t54\t", b"\tinf\t")
    files = {**cbioportal.EXAMPLE, "meta_clinical_patient.txt": meta, name: patient}
    del files["data_clinical_patient.txt"]
    s = cbioportal.read_study(files, license=LICENSE)
    p1 = s.patients["SYNTH-P1"]
    assert {e.source for e in p1.results["clinical"].entries} == {f"cbioportal: {name}"}
    assert [r.what for r in p1.rejected if "AGE" in r.reason] == [f"{name[:40]} row 6"]


def test_save_makes_one_relative_file_per_patient(tmp_path):
    store = Store(tmp_path)
    store.new("Already here", "breast")  # P-0001 is taken
    s = study()
    ids = cbioportal.save(s, store, author="test", kind="synthetic")
    assert ids == ["P-0002", "P-0003", "P-0004"]
    f = store.load("P-0003")
    assert (f.kind, f.dates, f.cancer) == ("synthetic", "relative", "breast")
    assert f.profile["study_patient_id"] == "SYNTH-P2" and f.profile["license"] == LICENSE
    assert f.profile["study"] == "synthetic_mini_study" and f.profile["vital_status"] == "deceased"
    assert "SYNTH-P2" not in f.id and "SYNTH-P2" not in f.title
    assert [v.event.rsplit(": ", 1)[-1] for v in f.versions[1:]] == ["clinical", "timeline",
                                                                     "mutations"]
    assert {e.kind for e in f.entries} == {"event", "treatment", "lab", "imaging", "sequencing"}
    death = next(e for e in f.entries if e.details.get("type") == "death")
    assert show_date(f, death.date) == "day 547"
    capecitabine = next(e for e in f.entries if e.name == "Capecitabine")
    assert show_date(f, capecitabine.date) == "day 15"


def test_save_writes_nothing_for_an_unusable_study(tmp_path):
    store = Store(tmp_path)
    assert cbioportal.save(cbioportal.read_study(cbioportal.EXAMPLE, license=""), store) == []
    s = study(meta_study__txt=None)
    assert cbioportal.save(s, store, kind="synthetic") == [] and store.ids() == []
    by_hand = study()
    by_hand.license = " "  # a Study built or changed by hand, with patients and no license
    assert cbioportal.save(by_hand, store, kind="synthetic") == [] and store.ids() == []
    assert "no license" in by_hand.unusable
    with pytest.raises(ValueError, match="kind"):
        cbioportal.save(study(), store, kind="local")


def death_file(tmp_path, months: bytes):
    patient = cbioportal.EXAMPLE["data_clinical_patient.txt"].replace(b"17.97", months)
    s = study(data_clinical_patient__txt=patient)
    store = Store(tmp_path)
    ids = cbioportal.save(s, store, kind="synthetic")
    return s, store.load(ids[1])  # SYNTH-P2, deceased


@pytest.mark.parametrize("months", [b"NA", b"soon"])
def test_a_death_with_no_usable_months_stays_a_death(tmp_path, months):
    s, f = death_file(tmp_path, months)
    deaths = [e for e in f.entries if e.details.get("type") == "death"]
    assert len(deaths) == 1 and deaths[0].date is None
    assert "OS_STATUS 1:DECEASED, no usable OS_MONTHS" in deaths[0].details["note"]
    assert f.profile["vital_status"] == "deceased"
    os_ = outcomes.endpoints(f)["os"]
    assert "reason" in os_ and os_.get("event") is not False
    refused = [r.reason for r in s.patients["SYNTH-P2"].rejected]
    assert any("OS_MONTHS 'soon'" in r for r in refused) == (months == b"soon")


def test_a_stray_tab_refuses_the_row_and_a_trailing_tab_does_not(tmp_path):
    tl = cbioportal.EXAMPLE["data_timeline_treatment.txt"] + (
        b"SYNTH-P1\t200\t\t\tTREATMENT\tMedical Therapy\tChemo\tDocetaxel\n"   # a stray tab
        b"SYNTH-P1\t210\t\tTREATMENT\tMedical Therapy\tChemo\tDocetaxel\t\n")  # a trailing one
    maf = cbioportal.EXAMPLE["data_mutations.txt"] + (
        b"KRAS\tMissense_Mutation\tSYNTH-P1-T1\tp.G12D\t10\t5\t\n"
        b"NRAS\tMissense_Mutation\tSYNTH-P1-T1\tp.Q61K\t10\t5\textra\n")
    s = study(data_timeline_treatment__txt=tl, data_mutations__txt=maf)
    whats = {r.what: r.reason for r in s.rejected}
    assert whats["data_timeline_treatment.txt row 5"] == "the row has 8 cells, the header 7"
    assert whats["data_mutations.txt row 8"] == "the row has 7 cells, the header 6"
    p1 = s.patients["SYNTH-P1"]
    docetaxel = [e for e in p1.results["timeline"].entries if e.name == "Docetaxel"]
    assert [e.date for e in docetaxel] == ["2000-07-29"]  # day 210, read in place
    kras = [v for v in p1.results["mutations"].entries[0].details["variants"]
            if v["gene"] == "KRAS"]
    assert kras == [{"gene": "KRAS", "change": "p.G12D", "consequence": "Missense_Mutation",
                     "vaf": 0.3333, "alt": 5, "depth": 15}]


def test_saving_the_same_study_twice_adds_nothing(tmp_path):
    store = Store(tmp_path)
    assert len(cbioportal.save(study(), store, kind="synthetic")) == 3
    before = {i: store.load(i) for i in store.ids()}
    again = study()
    assert set(cbioportal.already(again, store)) == {"SYNTH-P1", "SYNTH-P2", "SYNTH-P3"}
    assert cbioportal.save(again, store, kind="synthetic") == []
    assert {i: store.load(i) for i in store.ids()} == before
    assert "3 of these patients are already files (P-0001, P-0002, P-0003)" in again.saved[0]


def test_a_failed_write_returns_what_was_saved_and_says_where_it_stopped(tmp_path, monkeypatch):
    store, real, calls = Store(tmp_path), Store.save, []

    def full(self, file):
        calls.append(file.id)
        if len(calls) == 2:
            raise OSError("No space left on device")
        real(self, file)

    monkeypatch.setattr(Store, "save", full)
    s = study()
    assert cbioportal.save(s, store, kind="synthetic") == ["P-0001"]
    assert s.saved[-1] == ("saved 1 of 3: P-0001 to P-0001; stopped at patient SYNTH-P2: No "
                           "space left on device")


def test_rows_repeated_exactly_are_said(tmp_path):
    tl = cbioportal.EXAMPLE["data_timeline_labs.txt"] + (
        b"SYNTH-P1\t10\t\tLAB_TEST\tCA 15-3\t44\tU/mL\n")
    s = study(data_timeline_labs__txt=tl)
    cbioportal.save(s, Store(tmp_path), kind="synthetic")
    assert "1 row repeats an entry of the same patient exactly: left out" in s.saved


def test_one_study_file_alone_is_detected_and_refused_with_a_note(monkeypatch):
    monkeypatch.setattr(intake, "ROUTES", intake.ROUTES + ("cbioportal",))
    for name in ("data_clinical_patient.txt", "meta_study.txt", "data_timeline_labs.txt"):
        assert "cbioportal" in intake.detect(name, cbioportal.EXAMPLE[name])
    assert "cbioportal" not in intake.detect("labs.csv", b"date,analyte,value\n")
    r = cbioportal.ADAPTER.read(cbioportal.EXAMPLE["meta_study.txt"], filename="meta_study.txt")
    assert r.entries == [] and "files together" in r.rejected[0].reason and r.notes
