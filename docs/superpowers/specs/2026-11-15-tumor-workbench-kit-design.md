# Tumor Workbench Kit: design (2026-11-15)

## Intent
Prakhar's hackathon entry MuFFLe++ (breast cancer, submitted 2026-10-29) proved an idea he wants to
reuse at future hackathons: a cancer app made of several workbenches, each a deep analysis of one
kind of tumor data, useful for one test in the moment and for following one patient over time. He
wants more ways to put patient information in, and code that a future Claude session can find in
his notes vault and start from instead of rebuilding.

This kit is that starting point: a small, general Python library plus a demo app. A future project
installs or copies it, adds its own cancer-specific content, and has a working patient-file app on
day one.

Words in this document that are the user's: the idea above, "more ways to add patient
information", and the choice of one general kit over separate repos or a guide only. Everything
else is Claude's call and is marked as such where it matters.

## Goals
1. A patient file that is saved to disk, can be started from nothing, and holds dated entries
   (tests, treatments, events) and numbered versions.
2. Many ways in. Ten intake routes behind one registry, each checking its input at the boundary,
   listing what it refused and why.
3. One patient over time: an ordered timeline and a comparison of any two versions.
4. A workbench contract so a new test type is one logic module plus one page, with four general
   worked examples (labs, sequencing, documents, imaging).
5. The science rules of MuFFLe++ built into the types, so every project inherits them: each
   finding is labeled observed, model inference or hypothesis; each threshold names its source
   (guideline, literature, calibration or placeholder); each module has a status (implemented,
   experimentally validated, planned); synthetic data is labeled synthetic.
6. A demo app that shows all of it on two hand-written synthetic patients of different cancers.
7. Tests for every route and rule, runnable with one command.

## Non-goals (version 0.1)
- The deep MuFFLe++ workbenches (slide map, scan map, omics, evolution), the survival model,
  federated training and the LLM case agent. They stay in MuFFLe++ and are listed in
  `docs/backlog.md` as "lift next", with the source file for each.
- A database server, user accounts, several writers at once.
- Reading scanned pages or pixels with a model. The kit accepts those files, stores them and marks
  them queued; a project plugs in its own reader.
- Any real patient data. Public or synthetic data only.

## Anti-goals (these make it a failure even if it runs)
- Breast-specific or TCGA-specific code in the library core.
- A framework so abstract that adding a workbench or an intake route takes more than one new
  module and one registry line.
- Anything that shows an inference as an observation, or a placeholder threshold as validated.
- Reading a person's name, record number, address, contact detail or full birth date out of a
  structured record (FHIR, DICOM). Those fields are never read. Free text and attached files are
  a different matter: see Privacy boundary.
- Data files in the repo other than hand-written synthetic examples.

## Constraints
- Python 3.10 or later. The library core uses the standard library only. Optional extras: `pypdf`
  (PDF text), `pydicom` (DICOM headers), `streamlit` (the demo app). A missing extra never breaks
  an import of the core; the route that needs it says what to install.
- Runs on Linux and WSL2. Native Windows is not a target for the app (the user's PC blocks numpy
  there); the core's tests should still pass on native Windows.
- MIT license. Code adapted from MuFFLe++ keeps its notice: "Copyright (c) 2026 MuFFLe++
  contributors". `NOTICE.md` lists each adapted file and its source.
- Hackathon rules on earlier work: the kit is a library published ahead of an event. The README
  tells a future team to read the event's rule, disclose the kit, and build new work on top.
- The live repo is `Projects/tumor-workbench-kit/repo/` inside the user's notes vault, with its own
  git history and no remote until the user says so.

## Approaches considered
1. Guide only: notes on how to reuse MuFFLe++, no new code. Cheapest, but every event pays to
   untangle the breast-specific parts, and intake stays as it is. Done already as a first step.
2. **One general kit (picked by the user on 2026-11-15).** One repo, workbenches as modules.
3. Separate repos per test type. Each pullable alone, but the shared patient file would need a
   sixth repo that all depend on.

Inside approach 2 (Claude's calls): parsers that are already proven in MuFFLe++ are adapted with
their tests (lab CSV, VCF and MAF, PDF text, imaging-report reading, the sentence-level diff); the
model, the store and the new routes are written fresh.

## Design

### Layout
```
tumorkit/                  the library (standard library only)
  model.py                 Entry, Version, PatientFile, Finding, Alert, Source; labels; JSON round trip
  store.py                 Store: one JSON file per patient, attachments folder
  timeline.py              ordered events, the file as of a version, diff of two versions
  overview.py              overview cards and the attention queue across workbenches
  synthetic.py             builds the two synthetic patients from examples/
  examples/                the two hand-written stories; inside the package so they ship with it
  intake/
    __init__.py            Result, Rejected, Adapter, ADAPTERS, detect(), ingest()
    labs_csv.py  variants.py  document.py  imaging_report.py        adapted from MuFFLe++
    fhir.py  form.py  dicom.py  image.py  timeline_csv.py  patient_json.py   new
    labs_reference.py      analytes, canonical units, conversions (adapted)
  workbench/
    __init__.py            Workbench, REGISTRY, register(), for_kind()
    labs.py  sequencing.py  documents.py  imaging.py
app/                       the demo app (Streamlit)
  streamlit_app.py  pages/  theme.css  charts.py
tests/
docs/
```

### Model (`tumorkit/model.py`)
Plain dataclasses that turn into JSON and back without loss.

- `Entry`: `id` (unique in a file, "e0001"), `kind` ("lab", "sequencing", "pathology", "imaging",
  "document", "treatment", "procedure", "event", "record"), `date` (ISO date or None), `end_date`
  (treatments), `name`, `result` (one line a person reads), `workbench` (key of the workbench that
  opens it, "" for none), `status` ("implemented", "planned" or "queued"), `details` (dict the
  workbench reads), `source` (where it came from: file name and row, FHIR resource type and id,
  "typed by ...").
- `Version`: `n`, `created` (ISO datetime), `event` (what arrived, or why something was
  withdrawn), `author`, `entry_ids` (added in this version), `withdrawn` (ids of entries withdrawn
  in this version), `profile` (the profile fields set in this version; None removes a field).
- `PatientFile`: `id` (a local code such as "P-0001"), `kind` ("synthetic", "public" or "local"),
  `title`, `cancer`, `dates` ("calendar" or "relative") and `anchor` (ISO date or None; see
  Dates), `entries`, `versions`, `schema` (1). Derived, never stored: `profile` (the versions'
  profile fields merged in order: sex, birth year, diagnosis, stage, biomarkers), `active` (the
  entries not withdrawn), `latest` (the last version).
- `Finding`: `key` (stable, for diffs), `text`, `evidence` (observed, model inference or
  hypothesis), `workbench`, `entry_ids`, `detail` (may hold `value`, `unit`, `uncertainty`).
- `Source`: `kind` (guideline, literature, calibration, placeholder) and `cite`.
- `Alert`: `what`, `date`, `evidence`, `rule`, `threshold` (a `Source`), `trust` (strong, moderate,
  weak), `why_trust`, `consequence` (1 to 3), `opens` (workbench key and entry id).

Dates. `Entry.date` is always an ISO date or None, so ordering has one code path. A relative file
(for data sets that only give offsets, such as TCGA) has `dates = "relative"` and
`anchor = "2000-01-01"`, a constant that is plainly not real; an offset is stored as the anchor
plus days (a month is 30.4375 days) and shown as "day 120". A calendar file may set `anchor` (for
example the diagnosis date); rows that carry offsets are accepted only if it is set. A row with a
calendar date sent to a relative file, or an offset sent to a calendar file without an anchor, is
refused with the reason.

Files are never changed in place, and nothing is ever deleted from one.
`add_version(file, entries, event, author, withdraw=(), profile=None)` returns a new file with the
entries appended, ids assigned and one more version. A wrong or outdated entry is withdrawn by a
later version; a correction is a withdrawal plus the corrected entry in one version. `file.at(n)`
returns the file as it was at version n, without the entries withdrawn by then. `ingest` refuses
an entry equal to an active one (same kind, date, name, result and details) as "already in the
file", so importing a file twice adds nothing. Findings and alerts are not stored: each workbench computes them from a file, so
the report at an old version is `findings(file.at(n))`. (Claude's call. The ceiling: an old
report can change when the code changes. Store snapshots if a project needs fixed reports.)

`from_dict` checks required fields and types and raises `ValueError` with the field name, since a
file on disk may have been edited by hand.

### Store (`tumorkit/store.py`)
`Store(root)`: `ids()`, `load(id)`, `save(file)` (write to a temporary file, then replace),
`new(title, cancer, kind="local", profile=None)` (next free "P-0001"), `attach(file_id, name,
data)` (saves bytes under `attachments/<file_id>/`, named by content hash, returns the relative
path), `delete(id)`. One JSON file per patient, rewritten whole on save. (Ceiling: one writer.)

### Privacy boundary
The kit is for public or synthetic data only, and the app says so where files are imported.
Inside that rule:
- The structured routes (`fhir`, `dicom`) never read identifier fields. A birth date is reduced to
  the year. Tests prove that a name, an identifier and a birth date in the input do not reach the
  saved file.
- A DICOM file itself is never stored, because its header carries identifiers; only the listed
  header fields are kept.
- Free text (reports, notes) and attached files (images, scanned PDFs) are stored as they arrive,
  with whatever they contain, file metadata included. The kit does not de-identify
  free text and does not claim to: a pattern-based scrubber would give false assurance.
  `docs/privacy.md` says this plainly.
- `Entry.source` keeps the route and the file's base name, so a person can recognize an import.
  The `dicom` route is the exception: it never echoes the file's name, in a source or in a
  refusal, because exported scan files are often named after the patient.

(Claude's call, from the project's standing rule that no real patient data enters.)

### Intake (`tumorkit/intake/`)
Every route is a function `read(data, *, filename="", **options) -> Result`.
`Result`: `entries` (accepted, without ids), `rejected` (list of `Rejected(what, reason)`),
`profile` (fields to merge into the file), `notes` (things the person should know).
`Adapter`: `key`, `title`, `accepts(filename, head_bytes) -> bool`, `read`, `example` (a synthetic
sample), `status`, `needs` (the optional package, if any). `detect(filename, data)` lists the
adapters that accept a file. `ingest(file, result, event, author)` merges the profile and adds a
version. Size limits are checked before parsing.

| Key | Input | Output | Origin |
|---|---|---|---|
| `labs_csv` | CSV: date, analyte, value, unit, optional reference limit or interval | one lab entry per accepted row; known analytes converted to a canonical unit, others kept as reported | MuFFLe++ `parse_labs`, `lab_tests`, `reference_interval`, `labs_reference` |
| `variants` | annotated VCF (VEP CSQ or SnpEff ANN) or MAF, gzip allowed | one sequencing entry holding the protein-altering variants; `panel=None` keeps every gene, a set keeps that panel | MuFFLe++ `parse_variants`, `_vcf`, `_maf`, `short_change` |
| `document` | report or note as text or PDF | a document entry with the text and the facts found by rules; a PDF without a text layer is stored and queued unless an `ocr` function is passed | MuFFLe++ `read_text`, `document_test`, `scanned_test` |
| `imaging_report` | radiology report as text or PDF | an imaging entry with what its sentences state (progression, response or stable; sites named new); negated and hedged sentences set aside | MuFFLe++ `imaging_read`, `imaging_test` |
| `fhir` | FHIR R4 Bundle or single resource (JSON) | Patient: sex and birth year only. Condition: diagnosis, onset, stage summary. Observation: lab entries. DiagnosticReport: document entry. Medication resources: treatment entries. Procedure: procedure entries. ImagingStudy: imaging entry. Other types rejected with the reason | new |
| `form` | values typed into a form | profile fields, a lab value, a treatment line, an event, a note; the field list is data so an app can draw the form from it | new |
| `dicom` | one DICOM file | an imaging entry from the header: modality, study date, descriptions, body part, size, spacing. Never a name, an id, a birth date or pixels | new (MuFFLe++ only queued it) |
| `image` | PNG or JPEG | stored as an attachment, entry queued for a reader | MuFFLe++ `image_test` |
| `timeline_csv` | CSV: date, kind, name, end date, note | treatment, procedure and event entries | new |
| `patient_json` | a file exported by the kit | a whole new patient file | new |

Fact rules for documents are data: a list of named patterns per cancer, with a small general set
(tumor size, grade, stage, margins, nodes) and the breast set from MuFFLe++ as the first example.

### Timeline (`tumorkit/timeline.py`)
`events(file)` gives rows ordered by date with a lane per kind. `diff(file, a, b)` gives entries
added and withdrawn, findings added, removed and changed (matched by `Finding.key`), alerts raised and cleared,
and profile fields changed. A numeric finding that changed says whether the change is inside or
beyond its stated uncertainty. `inline(before, after)` marks changed words in two texts (adapted
from MuFFLe++ `version_diff`).

### Workbenches (`tumorkit/workbench/`)
`Workbench`: `key`, `title`, `kinds` (entry kinds it opens), `status`, and three pure functions of
a file: `summary`, `findings`, `alerts`; plus `page`, the dotted path of its app page, loaded only
by the app so the library never imports Streamlit.

- `labs`: series per analyte, the latest value against its reference interval (the report's own
  interval, else the reference table's, each with its source), rise rules given as data. Each rule
  names its source and the cancers that source covers, and is applied only to files of those
  cancers. The one shipped rule is the EGTM breast tumor-marker rise (25 percent over the previous
  value with the second value above the interval; CA 15-3, CEA, CA 27.29), source literature. No
  rule is shipped for colorectal cancer, so the colorectal example shows CEA against its interval
  and no rise alert, and Methods says a rule with its own source is missing.
- `sequencing`: variants across samples, first and last seen, allele fraction over time when read
  counts exist, an alert when a variant is seen for the first time after the first sample.
- `documents`: the documents, their extracted facts with the sentence behind each, and facts that
  disagree between two documents.
- `imaging`: studies from DICOM headers, FHIR and reports; the reports' stated reads over time.

### Overview (`tumorkit/overview.py`)
One card per workbench from `summary`, and the attention queue: every alert ordered by consequence
times trust weight, the weights labeled placeholder.

### Demo app (`app/`)
Patients (list, search, new patient) → the file (profile, overview cards, attention queue, Import
with route detection, example files and the refused rows) → a page per workbench → Timeline
(lanes, compare two versions) → Methods (every rule and threshold with its source, the status of
every workbench and route). It reuses the light clinical theme of MuFFLe++. No hackathon or demo
wording inside the app, as in MuFFLe++.

### Synthetic examples (`tumorkit/examples/`, `tumorkit/synthetic.py`)
Two patients written by hand and labeled synthetic in the file kind, the title and every page: one
breast, one colorectal. Each has labs over time, a pathology report, a sequencing file, imaging
reports and treatment lines, plus one sample file per intake route.

### Tests
pytest. Per route: accepts a good file, refuses bad rows with the reason, respects size limits.
FHIR and DICOM: a test that a name, an identifier and a birth date in the input never appear in
the saved file. Model round trip, store write and new id, `at(n)`, diff, each workbench's rules,
and a page-level test of every app page on both synthetic patients.

## Order of building
No date is set, so the kit is built in an order that makes it usable early: (1) model, store, the
intake registry and the workbench registry; (2) the ten routes; (3) timeline, overview and the
workbench logic; (4) the app; (5) docs. It installs from its folder with `pip install -e .`;
nothing is published to a package index.

## Left to the builder
Function names inside modules, the exact regular expressions, chart types, page layout details,
the wording of messages, and which MuFFLe++ helper functions to adapt versus rewrite, as long as
the contracts above hold and `NOTICE.md` stays accurate.

## Calls made by Claude, for the user to overturn
- The name (Tumor Workbench Kit, package `tumorkit`) and the location inside the vault.
- The ten routes and the four example workbenches.
- Findings recomputed rather than stored; one JSON file per patient.
- Streamlit for the demo app, because MuFFLe++ uses it.
- Two synthetic patients, breast and colorectal.
- Not yet published. Putting it on GitHub, and under which account, is the user's decision.
- The user should tell the MuFFLe++ teammate that parts are adapted here under the MIT license.

Added after a fresh reader checked this document (2026-11-15):
- The privacy boundary: structured routes drop identifiers; free text and attachments are stored
  as they arrive, under the public-or-synthetic rule.
- Entries can be withdrawn but never deleted, and a repeated import adds nothing.
- Dates are stored as ISO dates, with a fixed fake anchor for relative files.
- A rise rule applies only to the cancers its source covers; none is shipped for colorectal.
- No deadline: built in the order above, in one session where possible.

Added during the build, after reviews of each part (2026-11-15):
- Alerts carry a stable `key` like findings, and the comparison of two versions matches by it.
- The comparison always reads forward in time, whichever order the two versions are given in.
- An imaging alert comes from the newest report that states a status, so a later report that
  states response or stable disease clears an earlier progression alert.
- A value whose reading is ambiguous (a thousands separator that could be a decimal) is refused,
  never guessed.
- The example stories live inside the package (`tumorkit/examples/`), each with a `story.json`
  that lists its imports in order.
