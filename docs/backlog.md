# Backlog

What version 0.1 leaves out, in the order it is likely to be wanted.

## Lift next from MuFFLe++

MuFFLe++ (`https://github.com/ps131-cell/muffle-plus-plus`, MIT) holds deeper parts that were
left out of 0.1 because they are large or tied to breast cancer. Each row names the files to
start from. Anything lifted goes into `NOTICE.md`.

| Part | MuFFLe++ files | What it needs to become general |
|---|---|---|
| Slide map: a scored tissue section as a zoomable map with views, search and export | `src/muffle/workbench/tile_map.py`, `slide_search.py`, `slide_export.py`, `viewer.py`, `app/workbenches/slide_viewer.py` and its `slide_viewer_frontend/` | the tissue classes are the five of the BCSS breast set (`slides.py`, `invasion.py`); make the class list data. The map itself came from the Ashby colon analyzer, so an entry that uses it discloses both projects |
| Scan map: MRI and mammography with views per slice | `src/muffle/workbench/radiology_map.py`, `radiology_search.py`, `radiology_export.py` | breast MRI kinetics and mammography views are built in; split the viewer from the breast content |
| Safety for notes written by a language model | `src/muffle/report/budget.py` (hard spending cap), `grounding.py` (a note may state only what the tools returned), `evidence_chain.py` (each sentence linked to its source) | `budget.py` uses `fcntl`, so Linux only; the agent in `nemotron.py` is written for one provider |
| Survival model and federated training | `src/muffle/models/fusion.py`, `engine.py`, `losses.py`, `metrics.py`, `experiment.py`, `fl/client.py`, `jobs/fedavg_job.py`, `data/partition.py` | the cohort loader `data/tcga.py`; keep the baselines (clinical only, one site alone, pooled) |
| Lookups across files: search every file, similar patients | `src/muffle/cohort.py`, `overview.py` | field names are breast's |
| Review marks: a ledger of what a clinician agreed or disagreed with | `src/muffle/feedback.py`, `app/feedback_page.py` | little; it is nearly general |
| Evidence lookups | `src/muffle/report/civic.py` (CIViC), `trials.py` (ClinicalTrials.gov), `vep.py` (Ensembl VEP) | check the gene lists; these call outside services |

## Gaps in the kit itself

- **A rise rule for other cancers.** Only the EGTM breast tumor-marker rule is shipped. A rule
  for another cancer needs its own published source in `tumorkit/workbench/labs.py`; until then
  that cancer's markers are shown against their interval and raise no rise alert.
- **The rise rule compares only the latest two dated values.** Two specimens of one day are
  compared with each other, and a rise followed by a fall raises nothing, even when the rise
  alone met the rule.
- **An undated imaging report never wins.** The newest stated read is taken from the dated
  reports first, so an undated report with a stated read never outranks a dated one.
- **Report facts are simple patterns.** A receptor is read only when its status follows its name
  ("ER positive", "HER2: negative"). "ER/PR positive", "positive for ER and PR" and "ER+" are not
  read, and a HER2 status of "equivocal" is set aside as a hedge (its IHC score is still read).
  A grade needs its system or a differentiation phrase ("Nottingham grade 2", "moderately
  differentiated"), so a bare "Grade: 2" is not read, and neither is "TNM stage IIA". A sentence
  longer than 500 characters is cut, and a fact that falls across the cut is missed.
  MuFFLe++ `src/muffle/workbench/documents.py` has the fuller receptor rules.
- **A negation joined to a word by punctuation can be missed.** When an edge of the
  80-character window that looks for a negation falls inside a word, the edge moves to the next
  space, so a negation joined to that word by punctuation ("x(no residual tumor") is cut off
  with it, and a negated fact could be shown as stated.
- **A DICOM file cut short inside its last element** is read with a partial value for that
  element rather than refused.
- **FHIR Conditions.** A Condition's diagnosis and stage are kept in the profile even when its
  dated event is refused. With several Conditions, the profile takes the first one that has a
  stage, so a staged comorbidity listed first would win over the cancer.
- **Re-importing a withdrawn entry adds it back.** Duplicates are checked against the active
  entries only, so an entry that was withdrawn comes back if the same file is imported again.
- **Numbers that could be read two ways are refused.** In a tab or semicolon file a value with
  exactly three digits after its separator ("6,500", "2.450") could be thousands or a decimal,
  so the row is refused with that reason. Write such a value without the separator or with a
  different number of decimals.
- **Rounding at a limit.** A converted lab value and its interval are rounded to four significant
  digits (as in MuFFLe++), so a value within 0.05 percent of a limit can come out equal to it.
  Comparing before rounding would remove this.
- **Allele fractions from a VCF.** The `variants` route reads them from a MAF's read counts, not
  from a VCF's sample columns.
- **A scanned radiology report.** The `imaging_report` route refuses a PDF with no text layer
  and says to import it as a document; it does not queue it.
- **A reader for scanned pages and images.** The `document` route takes an `ocr` function and the
  `image` route queues files; no reader is shipped.
- **More record formats.** HL7 version 2 messages and C-CDA documents are common and not read.
  FHIR resources beyond the nine read today are refused with a reason.
- **Fixed reports.** Findings are recomputed from the entries, so an old version's report can
  change when a rule changes. A project that needs reproducible reports should store each
  version's findings.
- **More than one writer.** The store rewrites one JSON file per patient with no lock.
- **No fsync.** A save writes a temporary file and replaces the old one, but does not fsync it
  first, so a power cut just after a save can leave an empty or partial file on some file
  systems.
- **`timeline.inline` of two identical texts longer than 72 characters** returns only their
  tail. A comparison shows only changed text, so nothing visible is lost.
- **Dates.** No date shifting, and partial dates (a year, or a year and month) become "no date".
- **The app is not tested on Python 3.10.** 3.10 is the stated floor. CI runs the library's tests
  on 3.10 and the app's tests on 3.12 only; the kit was built on 3.12 and 3.14.

## Gaps in the app

- **The address does not keep everything.** The patient search and the Import fields are not
  kept in the address, so a reload clears them.
- **Navigation is by buttons, not links**, so a view cannot be opened in a new tab.
- **No accounts.** Versions made in the app all have the fixed author "entered in the app".
- **No view shows a stored attachment.** An image or a scanned PDF is kept and listed as
  queued, but not displayed.

## Left open by the last review (2026-11-15)

Small, known, and not fixed. None can lose or corrupt a patient file.

- **Two values a hand edit can still break a workbench with.** Loading a file checks what the
  workbenches read, except a sequencing variant's `consequence` (it must be text) and the items
  of an imaging read's `new_sites` (they must be text). The app lists such a file as unreadable
  with the reason. A program that calls the workbenches itself gets an exception. The fix is two
  more lines in `tumorkit/model.py`'s `_check_details`.
- **An attachment can outlive a refused entry.** `ingest` stores an entry's file just before
  `add_version` checks the entry, so an entry refused at that last step leaves its file under
  `attachments/`. No route in the kit writes such an entry.
- **An imported patient file keeps its old attachment paths.** The app gives the file a new id,
  but the paths inside it still name the id it was exported under, and they point at nothing in
  the new store.
- **A few messages still repeat outside text in full.** Two error lines in the app, and the
  refusals in `labs_csv` that name an analyte, have no 40-character limit.
- **`python -m tumorkit.synthetic --help` makes a folder called `--help`.** The only option it
  knows is `--force`.
