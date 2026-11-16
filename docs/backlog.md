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
- **Report facts are simple patterns.** A receptor is read only when its status follows its name
  ("ER positive", "HER2: negative"). "ER/PR positive", "positive for ER and PR" and "ER+" are not
  read, and a HER2 status of "equivocal" is set aside as a hedge (its IHC score is still read).
  A grade needs its system or a differentiation phrase ("Nottingham grade 2", "moderately
  differentiated"), so a bare "Grade: 2" is not read, and neither is "TNM stage IIA". A sentence
  longer than 500 characters is cut, and a fact that falls across the cut is missed.
  MuFFLe++ `src/muffle/workbench/documents.py` has the fuller receptor rules.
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
- **Dates.** No date shifting, and partial dates (a year, or a year and month) become "no date".
- **Python 3.10 is the stated floor** but the kit was built and tested on 3.12 and 3.14. The CI
  workflow checks 3.10 once the repo has a remote.
