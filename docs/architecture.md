# How the kit fits together

```
 a file, a record,          Result                 PatientFile               findings, alerts
 typed values      ──────►  entries, refused  ───► entries + versions  ────► (computed, never stored)
                    route   rows, profile    ingest       │                       │
                                                          ▼                       ▼
                                                     Store (JSON)        overview, timeline, app
```

The idea: a cancer app made of several workbenches, each a deep analysis of one kind of tumor
data, useful for one test in the moment and for following one patient over time. The kit is the
part of that idea that is the same for every cancer.

## The patient file (`tumorkit/model.py`)

A `PatientFile` holds `entries` (dated things: a lab value, a sequencing result, a report, a scan,
a treatment line, a procedure, an event) and `versions`. Every change is a new version:

- `add_version(file, entries, event, author, withdraw=(), profile=None)` returns a **new** file.
  Files are frozen dataclasses and are never changed in place.
- Nothing is deleted. A wrong entry is **withdrawn** by a later version; a correction is a
  withdrawal plus the corrected entry in one version. `file.active` is what counts now.
- The profile (sex, birth year, diagnosis, stage, biomarkers) is the versions' profile fields
  merged in order, so it has a history too.
- `file.at(n)` is the file as it was at version `n`. This is what makes "in the moment" and "over
  time" the same code: the latest report is the workbenches run on the file, an old report is the
  workbenches run on `file.at(n)`.

Dates are ISO dates. A data set that only gives offsets (days from diagnosis) uses a relative
file: `dates="relative"`, a fixed fake anchor of 2000-01-01, shown as "day 120".

`Entry.details` is a dict whose keys depend on the entry's kind. That table is the contract
between the routes that write entries and the workbenches that read them; it is in the docstring
of `model.py`.

## The store (`tumorkit/store.py`)

`Store(folder)` keeps one JSON file per patient and an `attachments/` folder. A save writes a
temporary file and replaces the old one. A file that cannot be read (edited by hand, written by a
newer kit) is reported by `problems()` and does not stop the others from loading. One writer at
a time.

## Intake (`tumorkit/intake/`)

A route is a module with `read(data, *, filename="", file=None, **options) -> Result` and
`ADAPTER = register(Adapter(...))`. A `Result` holds the accepted entries, the rows it refused
with the reason for each, profile fields, notes for the person, and any bytes to keep.
`ingest(file, result, event, author, store)` turns a result into a version, refuses what is
already in the file, and stores attachments.

A route never raises on bad input. Wrong, empty and oversized files come back as a refusal.

| Route | Reads | Needs |
|---|---|---|
| `labs_csv` | lab values in a CSV (also from a spreadsheet: semicolons, tabs, decimal commas) | |
| `variants` | an annotated VCF (VEP or SnpEff) or a MAF, gzip allowed; any gene, or a panel | |
| `document` | a report or note as text or PDF; pulls out facts by rules that are data | `pypdf` for PDF |
| `imaging_report` | a radiology report; what its sentences state, negated and hedged ones set aside | `pypdf` for PDF |
| `fhir` | a FHIR R4 bundle or resource; never identifiers | |
| `form` | values typed into a form; the field lists are data, so an app draws the forms from them | |
| `dicom` | a DICOM file's header, eleven named fields; never identifiers or pixels | `pydicom` |
| `image` | a PNG or JPEG, stored and queued for a reader | |
| `timeline_csv` | treatments, procedures and events in a CSV | |
| `patient_json` | a whole patient file exported by the kit | |

`detect(filename, data)` lists the routes that accept a file, for an import dialog.

## Workbenches (`tumorkit/workbench/`)

A `Workbench` is three pure functions of a file plus a page name:

- `summary(file)`: a headline, a few lines and a count, for an overview card;
- `findings(file)`: what it found, each a `Finding` with a stable `key`;
- `alerts(file)`: what needs attention, each an `Alert`;
- `methods()`: the rules it applies and where each threshold comes from.

Version 0.1 ships four: `labs`, `sequencing`, `documents`, `imaging`. They are general starters.
The depth of a real project (a slide analysis, a scan analysis, a risk model) is a workbench that
project writes; `docs/backlog.md` lists the deep ones in MuFFLe++.

## Over time (`tumorkit/timeline.py`, `tumorkit/overview.py`)

`timeline.events(file)` orders the active entries by date in three lanes (tests, treatment,
events). `timeline.diff(file, a, b)` runs the workbenches on both versions and reports entries
added and withdrawn, findings added, removed and changed, alerts raised and cleared, and profile
fields changed. A numeric finding that changed says whether the change is inside or beyond its
stated uncertainty.

`overview.cards(file)` is one card per workbench; `overview.queue(file)` is every alert ordered by
consequence times trust. The trust weights are placeholders and say so.

## The science rules are types

- `Finding.evidence` and `Alert.evidence` must be `observed`, `model inference` or `hypothesis`;
  anything else raises.
- A threshold is a `Source(kind, cite)` whose kind is `guideline`, `literature`, `calibration` or
  `placeholder`. An alert on an observed fact with no threshold has `threshold=None`.
- A rule that comes from a source for one cancer is applied only to files of that cancer.
- A file's `kind` says whether its data is `synthetic`, `public` or `local`.

## The demo app (`app/`)

Streamlit, a thin shell: Patients → a file (profile, a card per workbench, the attention queue) →
Import → a view per workbench → Timeline → Methods. Navigation is by query parameters
(`?patient=P-0001&view=labs`). Patient files live in `TUMORKIT_HOME`, or `./workspace`; an empty
store gets the two synthetic patients. The library never imports the app.

A view is one function, `render(file, store)`, in `app/views/`. The shell finds a workbench's view
through its `page` string, so a new workbench needs no change to the shell. `app/ui.py` holds
what the views share: the top of a page (title, what it is for, the alerts to look at first), the
bottom (findings with their labels, rules with their sources), tables, chips, and `esc`, which
every piece of outside text goes through before it is shown.

## Where to extend

| To add | Change |
|---|---|
| a way in | a module in `tumorkit/intake/`, its name in `ROUTES` (`docs/adding-a-route.md`) |
| a test type | a module in `tumorkit/workbench/`, a view in `app/views/`, its name in `WORKBENCHES` (`docs/adding-a-workbench.md`) |
| facts to pull from reports for a cancer | a list in `tumorkit/intake/facts.py` `RULES` |
| an analyte, a unit, a reference interval | a row in `tumorkit/intake/labs_reference.py` `ANALYTES` |
| a rise rule with its source | a `RiseRule` in `tumorkit/workbench/labs.py` `RULES` |
| an example patient | a folder in `tumorkit/examples/` with a `story.json` |
