# Roadmap

Where the kit goes after version 0.1, and how far it has got. Updated at every merge.

## The target

A cancer-data app should be able to start from this kit with everything below the screen
already there: every common way of getting patient information in, a deep workbench for every
kind of test, the views across tests and across patients, sourced evidence, models with honest
baselines, and one set of tools that a user interface, a web API or a language model can call.
An entry built on it at an event then spends its time on what is new: its own question, its own
data and models, its own screens.

The kit stays a library. `docs/hackathon-reuse.md` says what an event's rules ask of work done
before the event; nothing here changes that.

## Parts and status

Status is one of: done (with the version), in progress, planned.

| Part | What it is | Starts from | Status |
|---|---|---|---|
| Patient file, store, timeline, overview | the core | 0.1 | done (0.1) |
| Intake: ten routes | lab CSV, VCF/MAF, documents, imaging reports, FHIR, forms, DICOM headers, images, timeline CSV, patient JSON | 0.1 | done (0.1) |
| Labs workbench | values against intervals, the EGTM breast rise rule | 0.1 | done (0.1) |
| Labs in depth | kinetics, treatment windows, baseline band, CTCAE grades, kidney function | MuFFLe++ `workbench/labs.py` | in progress (wave 1) |
| Evidence | CIViC, ClinicalTrials.gov, Ensembl VEP, PubMed; saved in the file as evidence entries | MuFFLe++ `report/civic.py`, `trials.py`, `vep.py` | in progress (wave 1) |
| Cohort | a row per patient, search across files, similar patients, where a patient sits | MuFFLe++ `cohort.py` | in progress (wave 1) |
| Review marks | agree / disagree on any finding, a ledger beside the files | MuFFLe++ `feedback.py` | in progress (wave 1) |
| Agent safety layer | tool registry over a file, hard spending cap, grounding check, evidence chain, scripted client | MuFFLe++ `report/` | in progress (wave 1) |
| Across tests | where two sources disagree; what the record lacks | MuFFLe++ `crosstest.py` | in progress (wave 1) |
| Sequencing in depth | evidence ladder, resistance watch, burden and allele fractions, predicted effect, pathways, variants over time, copy number | MuFFLe++ `workbench/genomics.py`, `genome.py` | planned (wave 2) |
| ctDNA | serial blood samples: allele fraction over time, molecular response, emerging variants | MuFFLe++ `workbench/ctdna.py` | planned (wave 2) |
| Omics | expression signatures, protein pathways, methylation, immune picture; gene lists as data | MuFFLe++ `workbench/omics.py` | planned (wave 2) |
| Evolution | clonal dynamics from serial samples, routes of resistance as hypotheses | MuFFLe++ `evolution.py` | planned (wave 2) |
| Documents in depth | fuller fact rules per cancer, documented against inferred, documents over time | MuFFLe++ `workbench/documents.py` | planned (wave 2) |
| Marker rules for more cancers | PSA, CA-125, CEA and others, each from its published criteria | research | planned (wave 2) |
| Worklist and version viewer | the patient list as a worklist; a fuller comparison of two versions | MuFFLe++ `workspace.py`, `version_diff.py` | planned (wave 2) |
| Response assessment | tumor measurements over time, RECIST arithmetic, waterfall and spider data | research | planned (wave 3) |
| Pathology slides | a scored section as a zoomable map, search, export; the class list is data | MuFFLe++ `tile_map.py`, `slides.py`, `viewer.py` | planned (wave 3) |
| Radiology scans | slices with contours, kinetics, comparison across dates | MuFFLe++ `radiology*.py` | planned (wave 3) |
| Treatment lines and outcomes | lines of therapy, time on treatment, endpoints, Kaplan-Meier | research | planned (wave 4) |
| Models | a survival model that takes missing layers, calibration, baselines, federated training | MuFFLe++ `models/`, `fl/` | planned (wave 4) |
| Synthetic cohort | many labeled synthetic patients per cancer for demos and tests | new | planned (wave 4) |
| Web API and MCP server | the tool registry over HTTP and over the Model Context Protocol | research | planned (wave 5) |
| Case agent | a note written by a language model through the safety layer, with a real client | MuFFLe++ `report/nemotron.py` | planned (wave 5) |
| More intake and exports | mCODE, cBioPortal study files, HL7 v2 and others in; mCODE and a one-page brief out | research | planned (wave 5) |

## How a wave runs

A wave is a set of parts that touch different files, built at the same time, each reviewed by a
fresh reader, then tested together and merged. Research reports that shape the later waves are
kept with the project's notes, not in this repo.

## What an event entry still builds

The question, the data set and its license check, any model trained for it, the screens, and
the numbers it reports with their baselines. The kit gives the frame those sit in.
