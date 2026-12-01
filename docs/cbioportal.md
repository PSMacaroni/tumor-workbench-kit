# cBioPortal study files in and out

Most public cancer genomics cohorts are shared as cBioPortal studies: a folder of meta files and
the data files they name (format: <https://docs.cbioportal.org/file-formats/>). The kit reads a
study into one patient file per patient (`tumorkit/intake/cbioportal.py`) and writes patient files
back out as a study (`tumorkit/export_cbioportal.py`).

## License first

Each public study carries its own terms. cBioPortal's data default is ODbL "unless otherwise
noted", and some studies forbid redistribution or commercial use (MSK-CHORD is CC BY-NC-ND,
GENIE allows no redistribution). So `read_study(files, license=...)` reads nothing until the
license text is given, and every saved file keeps it in its profile (`license`). Download a study
yourself and check its page; nothing in the kit fetches one, and no real study's content is in
this repo. The test study (`cbioportal.EXAMPLE`) is three made-up patients written by hand.

## Reading a study

```python
from tumorkit.intake import cbioportal
study = cbioportal.read_study({name: path.read_bytes() for ...}, license="ODbL 1.0, ...")
study.unusable      # why nothing can be saved, or ""
study.patients      # the study's patient id -> StudyPatient (profile, results, rejected)
study.rejected, study.notes   # rows no patient takes; files and columns not read
ids = cbioportal.save(study, store)   # one new file per patient; [] when unusable
```

A data file is read through the meta file that names it (`data_filename`), as cBioPortal's
loader does; a data file no meta file names is listed as not read.

| What | Becomes |
|---|---|
| `meta_study.txt` | the study's id (profile `study`), its name (each file's title: "name: patient 3"), `type_of_cancer` as the kit's cancer unless `cancer=` is given ("mixed" needs `cancer=`) |
| clinical patient and sample files (four `#` header rows, then the columns) | profile: `sex` (SEX or GENDER), `age_at_diagnosis` (AGE), `diagnosis` (CANCER_TYPE_DETAILED, else CANCER_TYPE), `stage` (STAGE, AJCC_PATHOLOGIC_TUMOR_STAGE, PATHOLOGIC_STAGE or CLINICAL_STAGE, as stated), `vital_status` (OS_STATUS) |
| — | a diagnosis event (type `diagnosis`) on day 0: cBioPortal counts every day from the diagnosis |
| OS_STATUS with OS_MONTHS | an event of type `death` (1:DECEASED) or `last contact` (0:LIVING), at the months times 30.4375 days; 1:DECEASED with OS_MONTHS missing or refused is an undated death, so survival gives a reason instead of counting the patient alive |
| timeline `TREATMENT` | a treatment: name from AGENT, SUBTYPE or TREATMENT_TYPE; `drugs` [AGENT]; STOP_DATE its end |
| timeline `LAB_TEST` | a lab: TEST, RESULT (a number) and the kit's UNIT column; a value with no unit the reference table knows is refused, never guessed |
| timeline `IMAGING` | an imaging entry: DIAGNOSTIC_TYPE (modality), DIAGNOSTIC_TYPE_DETAILED, RESULT |
| timeline `STATUS` and any other event type | an event; its type when STATUS (or the event type) is exactly one of the kit's event types |
| timeline `SURGERY`, `SPECIMEN`, `SAMPLE ACQUISITION` | a procedure |
| timeline `SEQUENCING` of a sequenced sample | the date (and SPECIMEN_SITE, SPECIMEN_TYPE) of that sample's sequencing entry; a SPECIMEN row dates it when there is no SEQUENCING row |
| the MAF (`MUTATION_EXTENDED`) | one sequencing entry per sample, read by the `variants` route; t_depth is t_ref_count plus t_alt_count when the MAF has no t_depth |

A treatment's, procedure's or event's other columns are kept in its note ("SUBTYPE: Chemo");
columns not read on clinical, lab and imaging rows are listed in the study's notes.

**Identifiers.** A study's patient id is never a file id: each patient gets `Store.next_id()`
when saved, and the study's id is kept only as the profile field `study_patient_id` so the file
can be traced back to the public record. Sample ids name the sequencing entries.

**Not read yet:** copy number, structural variants, fusions, expression, methylation, protein
levels and generic assays (listed in the notes), case lists (the samples come from the clinical
files), DFS_STATUS and DFS_MONTHS (counted from the first treatment, not from diagnosis) and
every other survival pair.

**Refused, with the reason:** a clinical or timeline row whose cells do not match the header (a
stray tab would shift every later column; empty trailing cells are fine), a MAF row with more
cells than the header (a shorter one is padded, as MAF writers drop trailing cells), a file that
is empty or over 20 MB, a clinical file without
PATIENT_ID (and SAMPLE_ID for samples), a timeline file without PATIENT_ID, START_DATE,
STOP_DATE and EVENT_TYPE, a timeline row of a patient not in the clinical files, a MAF row of a
sample not in the sample file, a day that is not a whole number, a stop before its start, an age,
OS_STATUS or OS_MONTHS that is not one. A study with no patient, or no cancer, saves nothing.

**Saving.** `save(study, store, kind="public")` (or `kind="synthetic"`) leaves out a patient that
is a file already (`already(study, store)`: the same `study` and `study_patient_id`), so saving
a study twice adds nothing. A study with no id (no `cancer_study_identifier`) recognises no
earlier file, since its patient ids alone could be another study's: importing it twice makes a
second set, and the preview says so. A study with no license saves nothing. If a write fails part-way (a
full disk), it returns the ids saved so far and `study.saved` says where it stopped;
`study.saved` also says how many patients were left out and how many exact repeat rows were
dropped.

In the app: Import with no patient open ("Import a study" on the patient list) shows the Study
section: choose every file at once, say whether the study is public data or synthetic, state the
license, see the patients found (and those already files), entries per kind and what was
refused, then save. The built-in synthetic example is always saved as `synthetic`.

## Writing a study

**What this is and is not.** The export writes files in cBioPortal's study layout that the kit
reads back. A cBioPortal instance will not load them as written: its MAF needs NCBI_Build,
Chromosome, Start_Position, End_Position, Reference_Allele and Tumor_Seq_Allele2, and the kit
keeps no genomic positions or alleles; and `type_of_cancer` must be an OncoTree code, where the
kit writes its own cancer name.

```python
from tumorkit import export_cbioportal
files = export_cbioportal.write(patient_files, study_id="my_study", name="...", description="...")
# {"meta_study.txt": b"...", "data_clinical_patient.txt": b"...", ...}
```

It writes `meta_study.txt`, the clinical patient and sample files with their four header rows, a
timeline file per kind (treatment, lab_test, imaging, surgery, status, sequencing) with its meta
file, `data_mutations.txt` with `meta_mutations.txt`, and `case_lists/cases_sequenced.txt`.
Days count from each file's earliest diagnosis event (a relative file without one counts from its
own day 0). The patient id is `study_patient_id` when the file has one, else the file's id.

It **refuses** a `local` file (the kit does not de-identify), a calendar-dated file without a
diagnosis event, and a second file of the same patient (the same `study` and
`study_patient_id`, when the study has an id). A file with no `study_patient_id` (one the kit
made) is written under its file id, and so is one whose id is taken by another patient or sample
id; every replaced patient or sample id is named. `export_notes.txt`, among the files returned whenever there is anything to
say, lists the **licenses** (each distinct license text with its files, and the files with none
recorded), the refusals, the replaced ids and what is not written (documents, pathology, omics,
records, evidence, planned or undated entries, sequencing without a variant). `meta_study.txt`'s
description names the license when every file shares one, else says several apply and points to
the notes. A death with no date is written as 1:DECEASED with no OS_MONTHS.

Columns cBioPortal does not define carry the kit's own fields: NAME, NOTE, DRUGS, INTENT, LINE,
STOPPED_FOR, UNIT, LOW, HIGH and TYPE. Reading the study back gives the same entries
(`tests/test_export_cbioportal.py`), except a sequencing entry's counts of MAF records (`counts`)
and of records not kept (`rejected`): the export writes only the variants kept, so a study read
back counts only those.

**Limits.** The MAF has gene, classification, protein change and read counts only (see the start
of this section). An imaging entry keeps only its modality, description and result line, not a
report's text, read or lesions.
