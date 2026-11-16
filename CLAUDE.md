# Notes for Claude sessions working in this repo

Tumor Workbench Kit (`tumorkit`): a general starting point for cancer data apps. A saved patient
file with versions, ten intake routes, a timeline that compares versions, a workbench per test
type, and a Streamlit demo app. Design: `docs/superpowers/specs/2026-11-15-tumor-workbench-kit-design.md`.
How the parts fit: `docs/architecture.md`. What is left out: `docs/backlog.md`.

This repo lives inside the user's notes vault (`Projects/tumor-workbench-kit/repo/`). The project's
hub is `../context.md`: read it at the start of a session and update it in the same turn as any
change here.

## Commands
Run in WSL2, where `~/tumorkit` links to this folder and the environment is `~/tumorkit-venv`:
`make test` · `make lint` · `make demo-data` · `make app` (pass `PY=~/tumorkit-venv/bin/python`).
Native Windows runs the library's tests but not the app (this PC blocks numpy there).

## Rules
- Work on a branch. `main` moves only when `make test` and `make lint` pass. The remote is
  `https://github.com/PSMacaroni/tumor-workbench-kit`, private since 2026-11-15; making it public
  is the user's decision. CI runs on every push to `main` and on every pull request.
- The library (`tumorkit/`) uses the standard library only at import time and never imports
  Streamlit. `pypdf` and `pydicom` are imported inside the function that needs them.
- No cancer-specific code in the core. Cancer-specific content is data keyed by the cancer's name.
- A new intake route is one module in `tumorkit/intake/` plus its name in `ROUTES`
  (`docs/adding-a-route.md`). A new workbench is one module in `tumorkit/workbench/`, one view in
  `app/views/` and its name in `WORKBENCHES` (`docs/adding-a-workbench.md`).
- A route never raises on bad input. It returns what it accepted and lists what it refused, with
  the reason. Every route has tests for a good file, bad rows, an empty file, a file of the wrong
  kind and one over the size limit.
- A patient file is never changed in place (`add_version` returns a new one) and nothing is
  deleted from one (an entry is withdrawn).
- Keep `__pycache__` out of the vault: run Python with `-B` or `PYTHONDONTWRITEBYTECODE=1`.

## Science rules
- Every finding and alert is labeled observed, model inference or hypothesis. Never present an
  inference as an observation.
- Every threshold names its source: a guideline, the literature, a calibration or a placeholder.
  A placeholder must never look validated. A rule applies only to the cancers its source covers.
- Treatment content is what the record states, never a recommendation.
- Synthetic patients are labeled synthetic in the file, in the app and in the docs.

## Data rules
- Public or synthetic data only (`docs/privacy.md`). No real patient data enters this repo or a
  running demo.
- The only data files in the repo are the hand-written stories in `tumorkit/examples/`.
- `fhir` and `dicom` never read identifiers, and a DICOM file is never stored. Keep the tests that
  prove it passing.
- Code adapted from another project keeps its license notice and gets a row in `NOTICE.md`.
- Before using the kit at an event, read `docs/hackathon-reuse.md`.
