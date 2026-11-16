# Privacy boundary

**The kit is for public or synthetic data only.** It is a starting point for research and
teaching apps. It is not a clinical system and not a medical device, and nothing in it has been
reviewed for use with real patients.

## What the kit does

| Route | What it keeps | What it never reads |
|---|---|---|
| `fhir` | sex, the birth year, diagnosis text, stage summary, lab values, treatment names and dates, procedure names, imaging study descriptions; a DiagnosticReport's conclusion and plain-text presentedForm, kept as free text (see "It does not de-identify free text" below) | names, identifiers, addresses, phone numbers and other contact details, photos, the full birth date, resource ids |
| `dicom` | modality, study date, study and series descriptions, body part, image size, slice thickness, pixel spacing, manufacturer | every other header field, including the patient's name, id and birth date; the pixels. The DICOM file itself is not stored |
| `patient_json` | everything the exported file holds: its title, every entry with its source and free text, every version. Attachment paths in it still point at the store it was exported from, so they hold the id the file had there | nothing is left out; the app does not keep the file's own id (see below) |

Tests feed `fhir` and `dicom` a record that holds a name, a record number and a birth date, save
the result, and check that none of them is in the saved file (`tests/test_intake_fhir.py`,
`tests/test_intake_dicom.py`).

A patient file's own id is a local code such as `P-0001`. It is not taken from any imported
file: the app saves an imported patient file under the store's next free id
(`Store.next_id()`) and tells the person the new id, never the old one. A program that saves
`Result.new_file` itself should do the same.

## What the kit does not do

- **It does not de-identify free text.** A report or a note is stored as it arrives. If the text
  names a person, the saved file names that person. A pattern-based scrubber would miss names it
  has not seen and give false assurance, so the kit has none.
- **It stores attached files as they arrive.** A scanned PDF or an image is kept byte for byte
  under `attachments/`, with whatever its metadata holds.
- **It keeps the base name of an imported file** in `Entry.source`, so a person can recognize an
  import. A file called `jane_doe_labs.csv` leaves that name in the patient file. The one
  exception is the `dicom` route, whose source is just "DICOM header": exported scan files are
  often named after the patient.
- **It has no accounts, no access control and no encryption.** Patient files are plain JSON in a
  folder.
- **It does not shift dates.** Calendar dates are stored as given. A relative file (`dates:
  "relative"`) stores offsets from a fixed fake date instead.

## Before real data

Using this with data about real people is a different project. It needs, at the least: consent
or another legal basis, ethics approval, a data agreement with the source, de-identification done
and checked by people qualified to do it, access control, encryption at rest, and a security
review of wherever it runs. Check the license of every data set as well: some forbid showing
individual records at all.
