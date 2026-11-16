# Notice

Tumor Workbench Kit is released under the MIT License (see `LICENSE`).

## Adapted from MuFFLe++

Parts of the kit are adapted from MuFFLe++ (<https://github.com/ps131-cell/muffle-plus-plus>),
Copyright (c) 2026 MuFFLe++ contributors, MIT License. Everything else in the kit was written
fresh.

| Kit file | MuFFLe++ file | What was adapted |
|---|---|---|
| `tumorkit/intake/labs_csv.py` | `src/muffle/imports.py` | `parse_labs`, `reference_interval`, `lab_tests` (the entry shape), the column names |
| `tumorkit/intake/labs_reference.py` | `src/muffle/workbench/labs_reference.py`, `src/muffle/imports.py` | the table of 17 analytes with their units, conversions, reference intervals and source text; `convert`, `interval`, the alias lookup; `_scaled` |
| `tumorkit/intake/variants.py` | `src/muffle/imports.py`, `src/muffle/data/tcga.py` | `parse_variants`, `_vcf`, `_pick`, `_maf`, `short_change`, `_unzip` and their constants; `PROTEIN_ALTERING` |
| `tumorkit/intake/document.py` | `src/muffle/imports.py` | `read_text`, `document_test`, `scanned_test`, the example report |
| `tumorkit/intake/facts.py` | `src/muffle/workbench/documents.py`, `src/muffle/imports.py` | the patterns for size, grade, stage, margins, nodes, lymphovascular invasion and receptors (simplified); `stated` and its negation and hedge lists |
| `tumorkit/intake/imaging_report.py` | `src/muffle/imports.py` | `imaging_read`, `imaging_test` and their word lists |
| `tumorkit/timeline.py` | `src/muffle/version_diff.py` | `sentences`, `similarity`, `inline` |
| `tests/test_intake_variants.py`, `tests/test_intake_imaging_report.py` | `tests/test_imports.py` | the VCF, MAF, `short_change` and imaging-rule cases |
| `.streamlit/config.toml` | `.streamlit/config.toml` | the light theme (colours, IBM Plex faces, heading scale, radii), static serving |
| `app/theme.css` | `app/theme.css` | page gutters, heading labels, chips, the caption fix, compact controls, static-table styling, the number strip, info cards |
| `app/ui.py` (`top`, `bottom`, `strip`, `theme`) | `app/workbenches/_page.py`, `app/streamlit_app.py` | the order of a workbench page (title, what this is, look here first, the main view, details, sources); how the style sheet is loaded |
| `app/static/fonts/` | `app/static/fonts/` | the font files and `OFL.txt`, unchanged |

Not carried over: the breast driver panel, the guard that refuses MSK sample ids, months as the
unit of time, derived lab rows (adjusted calcium, eGFR) and toxicity grades.

## Other sources

- **Reference intervals** in `tumorkit/intake/labs_reference.py` are Mayo Clinic Laboratories'
  published adult reference values, read from its public test catalog on 2026-10-20 (by the
  MuFFLe++ project). Each row cites its test. They are one laboratory's intervals: an interval
  that comes with a result always takes precedence.
- **The one shipped rise rule** in `tumorkit/workbench/labs.py` cites the EGTM breast cancer
  recommendations (egtm.eu; Molina et al., Tumour Biol 2005).
- **Fonts**: IBM Plex Sans and IBM Plex Mono in `app/static/fonts/`, SIL Open Font License 1.1
  (`app/static/fonts/OFL.txt`).

## How it was written

With Claude Code. Each commit's trailer names the model that wrote it.
