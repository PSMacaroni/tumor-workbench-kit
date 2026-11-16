# Tumor Workbench Kit Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A general Python library (`tumorkit`) and demo app for cancer data apps: a saved patient file with versions, ten intake routes, a timeline with version diff, and a workbench per test type.

**Architecture:** Immutable dataclasses saved as one JSON file per patient. Intake routes and workbenches are plain modules that register themselves; findings and alerts are pure functions of a file and are never stored. The Streamlit app is a thin shell over the library and the library never imports it.

**Tech Stack:** Python 3.10+ standard library; optional `pypdf`, `pydicom`, `streamlit`; `pytest`, `ruff`.

**Spec:** `docs/superpowers/specs/2026-11-15-tumor-workbench-kit-design.md` (read it with this plan).

## Global Constraints

- Python 3.10 or later. Nothing under `tumorkit/` imports a third-party package at module import time; `pypdf` and `pydicom` are imported inside the function that needs them, and a missing one produces a `Rejected` whose reason names the package. Nothing under `tumorkit/` imports `streamlit`.
- No breast-specific or TCGA-specific code in the core. Cancer-specific content is data keyed by the cancer's name (`"breast"`, `"colorectal"`).
- Every `Finding` and `Alert` carries `evidence` from `("observed", "model inference", "hypothesis")`. Every threshold is a `Source` whose `kind` is one of `("guideline", "literature", "calibration", "placeholder")`. An alert that rests on an observed fact with no threshold has `threshold=None`.
- `fhir` and `dicom` never read a name, identifier, address, contact detail or full birth date. A DICOM file is never stored.
- The only data files in the repo are hand-written synthetic examples, each saying so in its first line or field.
- `ruff` line length 100. Tests are `pytest` files under `tests/`.
- Run tests from WSL: `wsl -e bash -lc "cd ~/tumorkit && ~/tumorkit-venv/bin/python -B -m pytest <paths>"` (`~/tumorkit` links to this repo; the environment has pytest, ruff, pypdf, pydicom and streamlit 1.67).
- MuFFLe++ is read-only at `C:\Users\Prakh\Downloads\muffle-plus-plus-main`. When a function is adapted from it, list the kit file, the MuFFLe++ file and the functions in the task report; `NOTICE.md` is written from those reports.
- Implementers do not run `git add` or `git commit` and do not use a browser tool. The session lead commits after checking each task. A task touches only the files it lists.

### Entry details by kind (the contract between routes and workbenches)

| `Entry.kind` | `workbench` | `details` keys |
|---|---|---|
| `lab` | `labs` | `analyte` str, `value` float, `unit` str, `low` float or None, `high` float or None, `ref_source` (`"the lab report"`, `"reference table"` or `""`), `ref_cite` str, `known` bool, `reported` str (value and unit as the file gave them) |
| `sequencing` | `sequencing` | `sample` str, `assay` str, `panel` list of str or None, `variants` list of `{gene, change, consequence, vaf, alt, depth}` (`change` like `"p.H1047R"`; `vaf` a fraction 0 to 1 or None), `rejected` int |
| `document`, `pathology` | `documents` | `doc_type` str, `text` str, `facts` list of `{name, value, sentence}`, `pages` int or None, `attachment` str or None, `queued_reason` str |
| `imaging` | `imaging` | `modality`, `body_part`, `description`, `text` (each str or None), `read` (`{status, new_sites, set_aside}` or None; `status` is `"progression"`, `"response"`, `"stable"` or None), `header` dict or None, `attachment` str or None |
| `treatment` | `""` | `intent` str, `note` str; `name` is the drug or regimen, `date` the start, `end_date` the stop |
| `procedure`, `event` | `""` | `note` str |

`Entry.name` is the analyte for a lab, the sample for sequencing, the title otherwise. `Entry.result` is one line a person reads, for example `"44 U/mL (reference below 30)"`.

## Review Focus

1. The same file imported twice, or two files with overlapping rows: the second import adds nothing and says "already in the file". (Tasks 1 and 2)
2. A CSV saved by a spreadsheet: UTF-8 byte-order mark, semicolon or tab separators, decimal commas, CRLF, blank trailing lines. Rows parse or are refused with a reason; nothing raises. (Tasks 2 and 3)
3. A patient JSON edited by hand or written by a newer kit: a missing field, a wrong type, `schema` 2. `from_dict` raises `ValueError` naming the field, the store still lists the other files, and the app shows the bad file as unreadable. (Tasks 1 and 6)
4. Dates out of order or missing: entries imported out of order, undated entries, a treatment that ends before it starts. The timeline orders by date with undated last, and the bad treatment is refused. (Tasks 3 and 4)
5. The wrong kind of file, an empty file, a file over the size limit, or a route whose optional package is not installed. The route refuses with a reason and no traceback. (Tasks 2 and 3)

---

### Task 1: Model, store and the two registries

**Files:**
- Create: `tumorkit/__init__.py`, `tumorkit/model.py`, `tumorkit/store.py`, `tumorkit/intake/__init__.py`, `tumorkit/intake/labs_reference.py`, `tumorkit/workbench/__init__.py`
- Test: `tests/test_model.py`, `tests/test_store.py`, `tests/test_intake_registry.py`, `tests/test_workbench_registry.py`

**Interfaces (Produces):**

`tumorkit/model.py`
```python
OBSERVED, INFERENCE, HYPOTHESIS = "observed", "model inference", "hypothesis"
EVIDENCE = (OBSERVED, INFERENCE, HYPOTHESIS)
IMPLEMENTED, VALIDATED, PLANNED, QUEUED = "implemented", "experimentally validated", "planned", "queued"
GUIDELINE, LITERATURE, CALIBRATION, PLACEHOLDER = "guideline", "literature", "calibration", "placeholder"
KINDS = ("lab", "sequencing", "pathology", "imaging", "document", "treatment", "procedure", "event", "record")
RELATIVE_ANCHOR = "2000-01-01"
DAYS_PER_MONTH = 30.4375
TRUST = {"strong": 1.0, "moderate": 0.6, "weak": 0.3}   # placeholder weights
DISCLAIMER = "Research and decision support for clinicians; not a diagnosis or a prescription."

Source(kind: str, cite: str = "")                         # frozen; kind checked
Entry(kind, name, result="", date=None, end_date=None, workbench="", status=IMPLEMENTED,
      details={}, source="", id="")                       # frozen
Version(n, created, event, author="", entry_ids=(), withdrawn=(), profile={})   # frozen
PatientFile(id, title, cancer, kind="local", dates="calendar", anchor=None,
            entries=(), versions=(), schema=1)            # frozen; tuples
    .profile -> dict   .active -> tuple[Entry, ...]   .latest -> Version
    .at(n: int) -> PatientFile   .entry(entry_id: str) -> Entry | None
    .to_dict() -> dict   PatientFile.from_dict(d: dict) -> PatientFile   # ValueError names the field
Finding(key, text, evidence, workbench="", entry_ids=(), detail={})    # frozen; evidence checked
Alert(what, evidence, rule, threshold: Source | None = None, date=None, trust="strong",
      why_trust="", consequence=2, opens=("", ""))        # frozen; .priority = consequence * TRUST[trust]

new_file(id, title, cancer, kind="local", dates="calendar", anchor=None, profile=None,
         author="", now=None) -> PatientFile              # version 1, event "File started"
add_version(file, entries=(), event="", author="", withdraw=(), profile=None, now=None) -> PatientFile
day_of(file, date: str | None) -> int | None              # days from the anchor
from_offset(file, days: float) -> str                     # ValueError when the file has no anchor
show_date(file, date: str | None) -> str                  # "2026-03-14", "day 120" or "no date"
```
`add_version` assigns ids `e0001`, `e0002`, ... continuing from the highest existing one; raises `ValueError` for an unknown kind, a date that is not ISO, a status outside `(IMPLEMENTED, PLANNED, QUEUED)`, a `withdraw` id that is not active, or a call that adds nothing. `now` is an ISO datetime for tests; the default is the current UTC time to the second. A relative file gets `anchor = RELATIVE_ANCHOR` in `new_file`.

`tumorkit/store.py`
```python
Store(root)
    .ids() -> list[str]            .load(file_id) -> PatientFile      # KeyError, ValueError
    .save(file) -> None            # temporary file then os.replace
    .new(title, cancer, kind="local", profile=None, dates="calendar", anchor=None, author="") -> PatientFile
    .attach(file_id, name, data: bytes) -> str     # "attachments/<file_id>/<sha256 first 16><ext>"
    .attachment(rel: str) -> bytes                 .delete(file_id) -> None
    .problems() -> dict[str, str]                  # file id -> why it cannot be read
```
A file id must match `^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$`, else `ValueError`. `new` allocates the next free `P-0001`. `ids()` lists every `*.json` stem, readable or not.

`tumorkit/intake/__init__.py`
```python
MAX_BYTES = 20 * 1024 * 1024
ROUTES = ("labs_csv", "variants", "document", "imaging_report", "fhir", "form", "dicom", "image",
          "timeline_csv", "patient_json")
Rejected(what: str, reason: str)                                   # frozen
Result(entries=[], rejected=[], profile={}, notes=[], blobs={}, new_file=None)
Adapter(key, title, accepts, read, example=None, example_name="", status=IMPLEMENTED, needs="", about="")
ADAPTERS: dict[str, Adapter]
register(adapter) -> Adapter        load_all() -> dict[str, Adapter]   # imports every module in ROUTES
detect(filename: str, data: bytes) -> list[str]
check_size(data: bytes, limit: int = MAX_BYTES, what: str = "file") -> None      # ValueError
parse_date(text: str) -> str | None                 # "2026-03-14" or "2026-03-14T10:00:00Z" -> "2026-03-14"
resolve_when(file, *, date=None, day=None, month=None) -> str | None   # the spec's Dates rule; ValueError(reason)
decode(data: bytes) -> str                          # UTF-8 with or without a byte-order mark, else latin-1
ingest(file, result, event, author="", store=None, now=None) -> tuple[PatientFile, list[Rejected]]
```
Every route module defines `read(data, *, filename="", file=None, **options) -> Result` and ends with `ADAPTER = register(Adapter(...))`. `read` never raises on bad input: it returns `refused(what, reason)`, a `Result` holding one `Rejected`. `accepts(filename, head)` receives the first 4096 bytes. An entry that carries a file sets `details["attachment"] = "blob:<n>"` and puts the bytes in `Result.blobs["blob:<n>"]`; `ingest` stores each blob with `store.attach` and writes the stored path into the entry, or sets the key to None when no store is given. `ingest` refuses an entry equal to an active one in kind, date, name, result and details with the reason "already in the file", merges `result.profile`, and returns the file unchanged when nothing is left to add.

`tumorkit/intake/labs_reference.py` (Task 1 writes the functions with an empty table; Task 2 fills the table and conversions and keeps these signatures)
```python
ANALYTES: dict[str, dict]
canonical(analyte: str, value: float, unit: str) -> tuple[str, float, str, bool]   # name, value, unit, known
reference(analyte: str) -> tuple[float | None, float | None, str] | None            # low, high, cite
lab_entry(analyte, value, unit, *, low=None, high=None, date=None, source="") -> Entry   # ValueError(reason)
```

`tumorkit/workbench/__init__.py`
```python
WORKBENCHES = ("labs", "sequencing", "documents", "imaging")
Workbench(key, title, kinds, status, summary, findings, alerts, methods=<returns []>, page="")   # frozen
REGISTRY: dict[str, Workbench]
register(wb) -> Workbench      load_all() -> dict[str, Workbench]      for_kind(kind: str) -> Workbench | None
```
Every workbench module ends with `WORKBENCH = register(Workbench(...))`. `summary(file) -> {"headline": str, "lines": list[str], "count": int}`; `findings(file) -> list[Finding]`; `alerts(file) -> list[Alert]`; `methods() -> list[{"rule": str, "source": Source | None, "status": str, "applies_to": str}]`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_model.py
NOW = "2026-01-01T00:00:00+00:00"
def lab(day, value): return Entry(kind="lab", name="CEA", result=f"{value} ng/mL", date=day, workbench="labs")

def test_add_version_assigns_ids_and_leaves_the_old_file_alone():
    f0 = new_file("P-0001", "Example", "breast", now=NOW)
    f1 = add_version(f0, [lab("2026-01-05", 3.6), lab("2026-02-05", 4.1)], "two values", now=NOW)
    assert [e.id for e in f1.entries] == ["e0001", "e0002"]
    assert f0.entries == () and f1.latest.n == 2 and f1.latest.entry_ids == ("e0001", "e0002")

def test_withdraw_hides_an_entry_from_then_on_but_keeps_it_in_the_file():
    f = add_version(new_file("P-0001", "Example", "breast", now=NOW), [lab("2026-01-05", 3.6)], "v", now=NOW)
    g = add_version(f, [lab("2026-01-05", 3.8)], "corrected value", withdraw=["e0001"], now=NOW)
    assert [e.id for e in g.active] == ["e0002"] and len(g.entries) == 2
    assert [e.id for e in g.at(2).active] == ["e0001"]

def test_profile_is_the_versions_merged_and_none_removes_a_field():
    f = new_file("P-0001", "Example", "breast", profile={"sex": "female", "stage": "II"}, now=NOW)
    g = add_version(f, profile={"stage": "IV", "sex": None}, event="restaged", now=NOW)
    assert g.profile == {"stage": "IV"} and g.at(1).profile == {"sex": "female", "stage": "II"}

def test_round_trip_and_bad_files():
    f = add_version(new_file("P-0001", "Example", "breast", now=NOW), [lab("2026-01-05", 3.6)], "v", now=NOW)
    assert PatientFile.from_dict(json.loads(json.dumps(f.to_dict()))) == f
    d = f.to_dict(); del d["cancer"]
    with pytest.raises(ValueError, match="cancer"): PatientFile.from_dict(d)
    with pytest.raises(ValueError, match="schema"): PatientFile.from_dict({**f.to_dict(), "schema": 2})

def test_labels_are_enforced():
    with pytest.raises(ValueError): Finding(key="k", text="t", evidence="certain")
    with pytest.raises(ValueError): Source("a hunch")

def test_relative_files_show_days():
    f = new_file("T-1", "Relative", "breast", dates="relative", now=NOW)
    assert f.anchor == "2000-01-01" and from_offset(f, 120) == "2000-04-30" and show_date(f, "2000-04-30") == "day 120"

def test_add_version_refuses_bad_input():
    f = new_file("P-0001", "Example", "breast", now=NOW)
    for bad in (Entry(kind="xray", name="x"), Entry(kind="lab", name="x", date="05/01/2026")):
        with pytest.raises(ValueError): add_version(f, [bad], "v")
    with pytest.raises(ValueError): add_version(f, event="nothing")
    with pytest.raises(ValueError): add_version(f, withdraw=["e9999"], event="v")
```
```python
# tests/test_store.py
def test_new_save_load_and_ids(tmp_path):
    s = Store(tmp_path); a = s.new("First", "breast"); b = s.new("Second", "colorectal")
    assert (a.id, b.id) == ("P-0001", "P-0002") and s.ids() == ["P-0001", "P-0002"] and s.load("P-0002") == b

def test_a_bad_id_and_a_broken_file_do_not_break_the_store(tmp_path):
    s = Store(tmp_path); s.new("First", "breast")
    with pytest.raises(ValueError): s.load("../etc")
    (tmp_path / "P-0009.json").write_text('{"id": "P-0009"}')
    assert "P-0009" in s.ids() and "P-0009" in s.problems() and "P-0001" not in s.problems()

def test_attach_is_named_by_content(tmp_path):
    s = Store(tmp_path); f = s.new("First", "breast")
    rel = s.attach(f.id, "scan of report.PDF", b"%PDF-1.7 example")
    assert rel.startswith("attachments/P-0001/") and rel.endswith(".pdf") and s.attachment(rel) == b"%PDF-1.7 example"
```
```python
# tests/test_intake_registry.py
def test_ingest_adds_a_version_and_refuses_what_is_already_there(tmp_path):
    s = Store(tmp_path); f = s.new("First", "breast")
    r = Result(entries=[lab_entry("CEA", 3.6, "ng/mL", date="2026-01-05", source="typed")], profile={"stage": "II"})
    g, dup = ingest(f, r, "one value"); assert len(g.active) == 1 and g.profile["stage"] == "II" and dup == []
    h, dup = ingest(g, r, "again"); assert h == g and dup[0].reason == "already in the file"

def test_ingest_stores_blobs(tmp_path):
    s = Store(tmp_path); f = s.new("First", "breast")
    e = Entry(kind="document", name="scan", status=QUEUED, details={"attachment": "blob:0"})
    g, _ = ingest(f, Result(entries=[e], blobs={"blob:0": b"abc"}), "scan", store=s)
    assert s.attachment(g.active[0].details["attachment"]) == b"abc"

def test_resolve_when_follows_the_dates_rule():
    cal = new_file("P-1", "c", "breast"); rel = new_file("T-1", "r", "breast", dates="relative")
    assert resolve_when(cal, date="2026-03-14") == "2026-03-14" and resolve_when(rel, month=4) == "2000-05-02"   # 122 days
    with pytest.raises(ValueError): resolve_when(cal, day=120)
    with pytest.raises(ValueError): resolve_when(rel, date="2026-03-14")
```
`tests/test_workbench_registry.py`: register a fake `Workbench` and check `for_kind` finds it by one of its `kinds`.

- [ ] **Step 2:** Run `pytest tests/test_model.py tests/test_store.py tests/test_intake_registry.py tests/test_workbench_registry.py`; expect import errors.
- [ ] **Step 3:** Implement the five modules to the signatures above.
- [ ] **Step 4:** Run the same command; expect all passing. Run `ruff check .`; expect no findings.
- [ ] **Step 5:** Commit: `core: patient file model, store and the intake and workbench registries`.

### Task 2: The four routes adapted from MuFFLe++

**Files:**
- Create: `tumorkit/intake/labs_csv.py`, `tumorkit/intake/variants.py`, `tumorkit/intake/document.py`, `tumorkit/intake/facts.py`, `tumorkit/intake/imaging_report.py`
- Modify: `tumorkit/intake/labs_reference.py` (fill `ANALYTES` and conversions; keep the four signatures)
- Test: `tests/test_intake_labs_csv.py`, `tests/test_intake_variants.py`, `tests/test_intake_document.py`, `tests/test_intake_imaging_report.py`

**Interfaces:**
- Consumes: `tumorkit/model.py` and `tumorkit/intake/__init__.py` as written (read them; they are the contract), and the Entry details table above.
- Adapt from MuFFLe++ `src/muffle/imports.py` (`parse_labs`, `lab_tests`, `reference_interval`, `read_text`, `document_test`, `scanned_test`, `parse_variants`, `_vcf`, `_pick`, `_maf`, `short_change`, `_unzip`, `imaging_read`, `stated`), `src/muffle/workbench/labs_reference.py`, the fact patterns in `src/muffle/workbench/documents.py`, the constant `PROTEIN_ALTERING` in `src/muffle/data/tcga.py`, and the matching tests in `tests/test_imports.py`. Do not carry `_reject_msk`, the breast driver panel, months as the time unit, or `muffle.workspace.Test`.
- Produces:
```python
labs_csv.read(data, *, filename="", file=None) -> Result
variants.read(data, *, filename="", file=None, panel=None, date=None, day=None, month=None, sample="") -> Result
document.read(data, *, filename="", file=None, date=None, day=None, month=None, doc_type="report",
              title="", cancer=None, ocr=None) -> Result
imaging_report.read(data, *, filename="", file=None, date=None, day=None, month=None, title="") -> Result
facts.RULES: dict[str, list]        facts.find(text: str, cancer: str | None = None) -> list[dict]   # {name, value, sentence}
```
- `labs_csv`: columns `date` or `day` or `month`; `analyte` (also `marker`, `test`); `value`; `unit`; optional `reference interval` or `reference limit`. Each accepted row is `labs_reference.lab_entry(...)`; each refused row is `Rejected("row 3", reason)`.
- `labs_reference`: reference intervals keep the Mayo catalog source text MuFFLe++ gives. Text that explains a tumor marker for breast cancer moves under a `"breast"` key or is made general.
- `variants`: one `sequencing` entry. `panel=None` keeps every gene; a set keeps that panel and counts the rest in `details["rejected"]`.
- `document`: `kind` is `"pathology"` when `doc_type == "pathology report"`, else `"document"`. A PDF needs `pypdf`. A PDF with no text layer uses `ocr(data) -> str` when given; otherwise the entry has `status=QUEUED`, `details["attachment"]="blob:0"`, `details["queued_reason"]="no text layer; needs a reader"`.
- `facts`: `RULES["general"]` finds tumor size, grade, stage, margins, lymph nodes and lymphovascular invasion; `RULES["breast"]` adds ER, PR, HER2 and Ki-67. `find(text, cancer)` applies general plus that cancer's rules and skips negated or hedged sentences the way MuFFLe++ `stated` does.
- Each module registers an `Adapter` with a short synthetic `example`.

- [ ] **Step 1: Write the failing tests**, porting the MuFFLe++ cases that still apply and adding:

```python
def test_a_spreadsheet_export_parses():          # Review Focus 2
    data = "\ufeffdate;analyte;value;unit;reference interval\r\n2026-01-05;CEA;3,6;ng/mL;<5\r\n\r\n".encode()
    r = labs_csv.read(data, filename="labs.csv")
    assert len(r.entries) == 1 and r.entries[0].details["value"] == 3.6 and r.rejected == []

def test_bad_rows_are_refused_with_the_row_and_the_reason():
    data = b"date,analyte,value,unit\n2026-01-05,CEA,high,ng/mL\nsoon,CEA,3.6,ng/mL\n2026-01-06,CEA,3.6,ng/mL\n"
    r = labs_csv.read(data)
    assert len(r.entries) == 1 and [x.what for x in r.rejected] == ["row 2", "row 3"]

def test_importing_twice_adds_nothing(tmp_path):  # Review Focus 1
    f = Store(tmp_path).new("First", "breast"); r = labs_csv.read(labs_csv.ADAPTER.example)
    g, _ = ingest(f, r, "labs"); h, dup = ingest(g, labs_csv.read(labs_csv.ADAPTER.example), "labs again")
    assert h == g and len(dup) == len(r.entries)

def test_offsets_need_a_relative_file_or_an_anchor():
    data = b"month,analyte,value,unit\n4,CEA,3.6,ng/mL\n"
    assert labs_csv.read(data).entries == [] and "anchor" in labs_csv.read(data).rejected[0].reason
    rel = new_file("T-1", "r", "breast", dates="relative")
    assert labs_csv.read(data, file=rel).entries[0].date == "2000-05-02"   # 4 months = 122 days

def test_any_gene_is_kept_without_a_panel_and_a_panel_filters():
    maf = variants.ADAPTER.example                 # holds ESR1 p.Y537S and PIK3CA p.H1047R
    assert {v["gene"] for v in variants.read(maf, date="2026-02-01").entries[0].details["variants"]} == {"ESR1", "PIK3CA"}
    e = variants.read(maf, date="2026-02-01", panel={"ESR1"}).entries[0]
    assert [v["change"] for v in e.details["variants"]] == ["p.Y537S"] and e.details["rejected"] == 1

def test_wrong_empty_and_oversized_files_are_refused_not_raised():   # Review Focus 5
    for mod in (labs_csv, variants, document, imaging_report):
        for data in (b"", b"\x89PNG\r\n\x1a\n" + b"\x00" * 64):
            r = mod.read(data, filename="x")
            assert r.entries == [] and r.rejected
    assert "too large" in labs_csv.read(b"a" * (MAX_BYTES + 1)).rejected[0].reason

def test_negated_and_hedged_sentences_state_nothing():
    text = "Synthetic example. No evidence of progression. Possible new lesion in the liver. Stable disease."
    read = imaging_report.read(text.encode(), date="2026-03-01").entries[0].details["read"]
    assert read["status"] == "stable" and read["new_sites"] == [] and len(read["set_aside"]) == 2

def test_a_scanned_pdf_is_queued_and_an_ocr_function_reads_it(monkeypatch): ...   # status QUEUED, blob:0; with ocr= the facts are found
def test_breast_facts_only_for_breast(): ...        # "ER positive (90%)" found with cancer="breast", absent with cancer="colorectal"
```
- [ ] **Step 2:** Run the four test files; expect failures.
- [ ] **Step 3:** Implement the modules.
- [ ] **Step 4:** Run the four test files and `tests/test_intake_registry.py`; expect all passing. `ruff check tumorkit tests`.
- [ ] **Step 5:** Report the NOTICE rows (kit file, MuFFLe++ file, functions). The lead commits: `intake: lab CSV, VCF and MAF, documents and imaging reports`.

### Task 3: The six new routes

**Files:**
- Create: `tumorkit/intake/fhir.py`, `tumorkit/intake/form.py`, `tumorkit/intake/dicom.py`, `tumorkit/intake/image.py`, `tumorkit/intake/timeline_csv.py`, `tumorkit/intake/patient_json.py`
- Test: `tests/test_intake_fhir.py`, `tests/test_intake_form.py`, `tests/test_intake_dicom.py`, `tests/test_intake_image.py`, `tests/test_intake_timeline_csv.py`, `tests/test_intake_patient_json.py`

**Interfaces:**
- Consumes: `tumorkit/model.py`, `tumorkit/intake/__init__.py`, and `labs_reference.lab_entry` (signature in Task 1; Task 2 is filling its table at the same time, so tests must not depend on a unit conversion).
- Produces:
```python
fhir.read(data, *, filename="", file=None) -> Result
form.FORMS: dict[str, list[form.Field]]     # "profile", "lab value", "treatment line", "event", "note"
form.Field(key, label, type, required=False, choices=(), help="")   # type: "text", "number", "date", "choice", "long text"
form.read(data: dict | bytes, *, form: str, file=None, filename="") -> Result
dicom.read(data, *, filename="", file=None, day=None, month=None) -> Result
dicom.TAGS: tuple[str, ...]                 # the only header keywords ever read
image.read(data, *, filename="", file=None, date=None, day=None, month=None, what="slide region") -> Result
timeline_csv.read(data, *, filename="", file=None) -> Result
patient_json.read(data, *, filename="", file=None) -> Result   # Result.new_file
```
- `fhir`: accepts a Bundle (`entry[].resource`) or one resource. Patient gives `profile["sex"]` from `gender` and `profile["birth_year"]` from the first four characters of `birthDate`, and nothing else. Condition gives `profile["diagnosis"]` (`code.text`, else the first coding's `display`), `profile["stage"]` (`stage[0].summary`), and an `event` entry dated by `onsetDateTime` or `recordedDate`. Observation with a `valueQuantity` gives a lab entry through `lab_entry` (`code.text` or coding display, `effectiveDateTime`, the first `referenceRange` low and high); one without a numeric value is refused with the reason. DiagnosticReport gives a `document` entry from `conclusion` and any `presentedForm` of type `text/plain` (base64). MedicationStatement, MedicationRequest and MedicationAdministration give `treatment` entries (name from `medicationCodeableConcept`, start and end from `effectivePeriod`, `effectiveDateTime` or `authoredOn`). Procedure gives a `procedure` entry. ImagingStudy gives an `imaging` entry (`started`, the first series' `modality.code`, `description`). Any other resource type is refused as "resource type not read yet". `Entry.source` is `"FHIR <ResourceType>"`, never the resource id.
- `form`: validates required fields, numbers and dates and returns the same entry shapes as the file routes. `profile` fills `Result.profile` with `sex`, `birth_year`, `diagnosis`, `stage` and free `biomarkers` (lines of `name: value`). `source` is `"typed"`.
- `dicom`: `pydicom.dcmread(io.BytesIO(data), stop_before_pixels=True, specific_tags=list(TAGS))`. `TAGS = ("Modality", "StudyDate", "StudyDescription", "SeriesDescription", "BodyPartExamined", "Rows", "Columns", "NumberOfFrames", "SliceThickness", "PixelSpacing", "Manufacturer")`. The entry date is `StudyDate` in a calendar file; a relative file needs `day` or `month`. No blob.
- `image`: PNG or JPEG by magic bytes. `what` picks the kind: `"slide region"` gives `pathology` with workbench `documents`, `"scan"` gives `imaging`, `"photo of a report"` gives `document`. Status `QUEUED`, `details["attachment"]="blob:0"`, `details["queued_reason"]="needs a reader"`.
- `timeline_csv`: columns `date` or `day` or `month`; `kind` (`treatment`, `procedure`, `event`); `name`; optional `end date`, `intent`, `note`. Same spreadsheet tolerance as `labs_csv` (use `intake.decode` and sniff comma, semicolon or tab).
- `patient_json`: `PatientFile.from_dict` on the decoded JSON; a `ValueError` becomes a `Rejected`.
- Each module registers an `Adapter` with a short synthetic `example` (`dicom` and `image` have none).

- [ ] **Step 1: Write the failing tests**

```python
BUNDLE = {"resourceType": "Bundle", "entry": [
  {"resource": {"resourceType": "Patient", "id": "MRN-778812", "name": [{"family": "Okonkwo", "given": ["Adaeze"]}],
                "identifier": [{"value": "MRN-778812"}], "telecom": [{"value": "555-0142"}],
                "address": [{"line": ["12 Harbour Road"]}], "gender": "female", "birthDate": "1961-07-23"}},
  {"resource": {"resourceType": "Condition", "code": {"text": "Adenocarcinoma of the sigmoid colon"},
                "stage": [{"summary": {"text": "Stage III"}}], "onsetDateTime": "2025-11-02"}},
  {"resource": {"resourceType": "Observation", "code": {"text": "CEA"}, "effectiveDateTime": "2026-01-05T08:30:00Z",
                "valueQuantity": {"value": 6.2, "unit": "ng/mL"}, "referenceRange": [{"high": {"value": 5}}]}},
  {"resource": {"resourceType": "Observation", "code": {"text": "Blood group"}, "valueString": "A positive"}},
  {"resource": {"resourceType": "MedicationStatement", "medicationCodeableConcept": {"text": "FOLFOX"},
                "effectivePeriod": {"start": "2025-12-01", "end": "2026-05-15"}}},
  {"resource": {"resourceType": "Coverage", "id": "x"}}]}

def test_fhir_reads_the_clinical_content():
    r = fhir.read(json.dumps(BUNDLE).encode())
    assert r.profile == {"sex": "female", "birth_year": 1961, "diagnosis": "Adenocarcinoma of the sigmoid colon", "stage": "Stage III"}
    assert sorted(e.kind for e in r.entries) == ["event", "lab", "treatment"]
    assert {x.reason for x in r.rejected} >= {"resource type not read yet"} and len(r.rejected) == 2

def test_fhir_never_keeps_an_identifier(tmp_path):
    s = Store(tmp_path); f = s.new("From FHIR", "colorectal")
    g, _ = ingest(f, fhir.read(json.dumps(BUNDLE).encode()), "FHIR bundle"); s.save(g)
    saved = (tmp_path / f"{g.id}.json").read_text()
    for secret in ("Okonkwo", "Adaeze", "MRN-778812", "555-0142", "Harbour", "1961-07-23"):
        assert secret not in saved

def test_dicom_reads_the_listed_header_fields_only(tmp_path):
    ds = pydicom.Dataset(); ds.PatientName = "Okonkwo^Adaeze"; ds.PatientID = "MRN-778812"; ds.PatientBirthDate = "19610723"
    ds.Modality = "MR"; ds.StudyDate = "20260214"; ds.StudyDescription = "MRI liver"; ds.Rows = 4; ds.Columns = 4
    ...  # write to bytes with pydicom (little-endian explicit VR), then:
    r = dicom.read(data, filename="okonkwo_mrn778812.dcm")
    e = r.entries[0]; assert (e.kind, e.date, e.details["modality"]) == ("imaging", "2026-02-14", "MR") and r.blobs == {}
    assert "Okonkwo" not in json.dumps(dataclasses.asdict(e)) and "MRN" not in json.dumps(dataclasses.asdict(e))

def test_dicom_without_pydicom_says_what_to_install(monkeypatch): ...   # reason contains "pydicom"

def test_a_treatment_cannot_end_before_it_starts():                    # Review Focus 4
    data = b"date,kind,name,end date\n2026-03-01,treatment,Letrozole,2026-01-01\n2026-03-01,treatment,Letrozole,\n"
    r = timeline_csv.read(data); assert len(r.entries) == 1 and "before" in r.rejected[0].reason

def test_form_validates_and_builds_entries():
    assert form.read({"analyte": "CEA", "value": "abc", "unit": "ng/mL", "date": "2026-01-05"}, form="lab value").entries == []
    r = form.read({"name": "Letrozole", "date": "2026-01-10", "end_date": "", "intent": "adjuvant"}, form="treatment line")
    assert (r.entries[0].kind, r.entries[0].name, r.entries[0].source) == ("treatment", "Letrozole", "typed")

def test_image_is_queued_with_its_bytes(): ...      # PNG magic -> status QUEUED, blob:0 in blobs; a text file is refused
def test_patient_json_round_trip_and_refusal(): ... # new_file equals the exported file; '{"id": 1}' is refused with the field name
def test_wrong_empty_and_oversized_files_are_refused_not_raised(): ...   # every route, as in Task 2
```
- [ ] **Step 2:** Run the six test files; expect failures.
- [ ] **Step 3:** Implement the modules.
- [ ] **Step 4:** Run the six test files; expect all passing. `ruff check tumorkit tests`.
- [ ] **Step 5:** Report. The lead commits: `intake: FHIR, typed forms, DICOM headers, images, timeline CSV and patient JSON`.

### Task 4: Timeline, overview and the four workbenches

**Files:**
- Create: `tumorkit/timeline.py`, `tumorkit/overview.py`, `tumorkit/workbench/labs.py`, `tumorkit/workbench/sequencing.py`, `tumorkit/workbench/documents.py`, `tumorkit/workbench/imaging.py`
- Test: `tests/test_timeline.py`, `tests/test_overview.py`, `tests/test_workbench_labs.py`, `tests/test_workbench_sequencing.py`, `tests/test_workbench_documents.py`, `tests/test_workbench_imaging.py`

**Interfaces:**
- Consumes: `tumorkit/model.py`, `tumorkit/workbench/__init__.py`, the Entry details table. Tests build entries by hand to that table; they do not call the routes (Tasks 2 and 3 run at the same time).
- Adapt from MuFFLe++ `src/muffle/version_diff.py`: `sentences`, `similarity`, `inline`.
- Produces:
```python
timeline.events(file) -> list[dict]     # {date, day, lane, kind, name, result, entry_id, version, end_date, withdrawn}
timeline.all_findings(file) -> list[Finding]        timeline.all_alerts(file) -> list[Alert]
timeline.diff(file, a: int, b: int) -> dict
timeline.summary_line(d: dict) -> str
timeline.inline(before: str, after: str, keep: int = 36) -> list[tuple[str, str]]   # ("same" | "added" | "removed", text)
overview.cards(file) -> list[dict]      # {key, title, status, headline, lines, count}
overview.queue(file) -> list[Alert]     overview.QUEUE_ORDER: str
labs.RiseRule(analytes, pct, needs_above_interval, source, cancers, confirm, name)     labs.RULES: list[RiseRule]
labs.series(file) -> dict[str, list[dict]]   # analyte -> [{date, value, unit, low, high, ref_source, entry_id, flag}]
sequencing.variants(file) -> list[dict]      # {gene, change, consequence, first_seen, last_seen, samples, vafs}
documents.facts(file) -> list[dict]          # {name, value, sentence, entry_id, date}
documents.conflicts(file) -> list[dict]      # {name, values: [{value, entry_id, date}]}
imaging.studies(file) -> list[dict]          # {entry_id, date, modality, body_part, description, status, new_sites}
```
- `events`: ordered by date, undated last, ties by entry id. `lane` is `"Tests"` for lab, sequencing, pathology, imaging and document, `"Treatment"` for treatment, `"Events"` otherwise. Withdrawn entries are left out unless `include_withdrawn=True`.
- `diff` returns `{"a", "b", "entries_added", "entries_withdrawn", "findings_added", "findings_removed", "findings_changed", "alerts_raised", "alerts_cleared", "profile_changed"}`. Findings match by `key`. A changed finding is `{"before", "after", "delta", "beyond_uncertainty"}`: `delta` is `after.detail["value"] - before.detail["value"]` when both are numbers, else None; `beyond_uncertainty` is `abs(delta) > max(before, after uncertainty)` when an `uncertainty` is given, else None. Alerts match by `(what, rule, opens)`. `diff(file, a, a)` is all empty.
- `labs`: `flag` is `"high"`, `"low"`, `"in range"` or `"no interval"`. One finding per analyte, key `labs:<analyte>:latest`, observed. `RULES` holds exactly one rule: `RiseRule(("CA 15-3", "CEA", "CA 27.29"), 25.0, True, Source(LITERATURE, "EGTM breast cancer recommendations (egtm.eu; Molina et al., Tumour Biol 2005)"), ("breast",), "confirm with a second specimen within a month", "EGTM breast")`. A rule is applied only when `file.cancer` is in its `cancers`. A rise gives a finding `labs:<analyte>:rise:<rule name>` (the shipped rule: `labs:CA 15-3:rise:EGTM breast`) and an alert with the same key, with `evidence=OBSERVED`, the rule's source as `threshold`, `consequence=2`, `trust="moderate"` and `why_trust` naming the confirmation still needed.
- `sequencing`: variants grouped by `(gene, change)` across sequencing entries in date order. Finding key `seq:<gene>:<change>`, observed. A variant first seen in a sample later than the first one raises an alert with `threshold=None`, rule `"first seen after the first sequenced sample"`, `consequence=3`.
- `documents`: findings `doc:<fact name>` from the newest document that states the fact, observed. A fact with different values in two documents is a finding `doc:<fact name>:conflict` and an alert, `consequence=1`, `threshold=None`.
- `imaging`: finding `img:<entry id>:read` for each report with a stated status, observed ("the report states ..."). The newest report stating progression raises an alert, `consequence=3`, `threshold=None`.
- `overview.queue` sorts by `priority` descending, then date descending. `QUEUE_ORDER` states that the weights are placeholders.
- Every workbench registers itself with `status=IMPLEMENTED`, a `methods()` list for its rules, and `page="app.views.<key>:render"`.

- [ ] **Step 1: Write the failing tests**

```python
def ca153(month, v):   # one CA 15-3 value, interval below 30
    return Entry(kind="lab", name="CA 15-3", date=f"2026-{month:02d}-05", workbench="labs", result=f"{v} U/mL",
                 details={"analyte": "CA 15-3", "value": v, "unit": "U/mL", "low": None, "high": 30.0,
                          "ref_source": "the lab report", "ref_cite": "", "known": True, "reported": f"{v} U/mL"})

def breast_file(values, cancer="breast"):   # values a month apart, all in version 2
    f = new_file("P-0001", "Example", cancer, now=NOW)
    return add_version(f, [ca153(m, v) for m, v in enumerate(values, start=1)], "labs", now=NOW)

def test_the_egtm_rise_needs_25_percent_and_a_value_above_the_interval():
    assert [a.what for a in labs.WORKBENCH.alerts(breast_file([20, 24]))] == []          # +20 percent
    assert [a.what for a in labs.WORKBENCH.alerts(breast_file([20, 26]))] == []          # +30 percent, still below 30
    a = labs.WORKBENCH.alerts(breast_file([28, 44]))[0]
    assert a.evidence == OBSERVED and a.threshold.kind == LITERATURE and "EGTM" in a.threshold.cite

def test_the_breast_rule_is_not_applied_to_another_cancer():
    assert labs.WORKBENCH.alerts(breast_file([28, 44], cancer="colorectal")) == []

def test_events_are_ordered_and_undated_come_last():                      # Review Focus 4
    f = add_version(new_file("P-0001", "x", "breast", now=NOW), [
        Entry(kind="event", name="undated"), Entry(kind="lab", name="b", date="2026-03-01"),
        Entry(kind="treatment", name="a", date="2026-01-01", end_date="2026-06-01")], "v", now=NOW)
    assert [e["name"] for e in timeline.events(f)] == ["a", "b", "undated"]
    assert [e["lane"] for e in timeline.events(f)] == ["Treatment", "Tests", "Events"]

def test_diff_reports_what_changed_between_two_versions():
    g = add_version(breast_file([28]), [ca153(2, 44)], "next value", now=NOW)
    d = timeline.diff(g, 2, 3)
    assert len(d["entries_added"]) == 1 and [x["after"].key for x in d["findings_changed"]] == ["labs:CA 15-3:latest"]
    assert d["findings_changed"][0]["delta"] == 16 and [a.rule for a in d["alerts_raised"]]
    assert timeline.diff(g, 3, 3)["entries_added"] == [] and timeline.summary_line(d)

def test_a_variant_first_seen_later_raises_an_alert(): ...     # PIK3CA in both samples, ESR1 p.Y537S only in the second
def test_two_documents_that_disagree_are_a_conflict(): ...     # grade 2 in one, grade 3 in the other
def test_progression_stated_in_the_newest_report_raises_an_alert(): ...
def test_queue_orders_by_consequence_times_trust(): ...
def test_cards_have_one_card_per_registered_workbench(): ...   # keys == ["labs", "sequencing", "documents", "imaging"]
```
- [ ] **Step 2:** Run the six test files; expect failures.
- [ ] **Step 3:** Implement the modules.
- [ ] **Step 4:** Run the six test files; expect all passing. `ruff check tumorkit tests`.
- [ ] **Step 5:** Report the NOTICE rows. The lead commits: `workbenches: labs, sequencing, documents, imaging; timeline diff and overview`.

### Task 5: Two synthetic patients, built through the routes

**Files:**
- Create: `tumorkit/synthetic.py`, `examples/breast/` and `examples/colorectal/` (each: `labs.csv`, `timeline.csv`, `pathology_report.txt`, `variants_1.maf`, `variants_2.maf`, `imaging_1.txt`, `imaging_2.txt`; colorectal also `record.fhir.json`), `examples/README.md`
- Test: `tests/test_synthetic.py`, `tests/test_registries_complete.py`

**Interfaces:**
- Consumes: every route's `read`, `ingest`, `Store`, `timeline.all_alerts`.
- Produces: `synthetic.build() -> list[PatientFile]` (ids `SYN-BREAST-001`, `SYN-CRC-001`, `kind="synthetic"`, titles starting "Synthetic patient"), `synthetic.write(store) -> list[str]`, and `python -m tumorkit.synthetic <root>`.
- Each import is its own version, in the order the story happened, so each file has at least six versions. The breast story includes a CA 15-3 rise that meets the EGTM rule, an ESR1 variant first seen in the second sample, and a later report stating progression. The colorectal story includes CEA above its interval with no rise alert, a KRAS variant, a FHIR record and a report stating response. Every example file starts by saying it is synthetic and written by hand.

- [ ] **Step 1: Write the failing tests**

```python
def test_both_patients_build_with_nothing_refused():
    files = synthetic.build(); assert [f.id for f in files] == ["SYN-BREAST-001", "SYN-CRC-001"]
    assert all(f.kind == "synthetic" and f.title.startswith("Synthetic patient") and len(f.versions) >= 6 for f in files)

def test_the_stories_show_what_they_should():
    breast, crc = synthetic.build()
    rules = {a.rule for a in timeline.all_alerts(breast)}
    assert any("EGTM" in (a.threshold.cite if a.threshold else "") for a in timeline.all_alerts(breast))
    assert "first seen after the first sequenced sample" in rules
    assert not [a for a in timeline.all_alerts(crc) if a.opens[0] == "labs"]

def test_every_route_and_workbench_is_registered():
    assert tuple(intake.load_all()) == intake.ROUTES and tuple(workbench.load_all()) == workbench.WORKBENCHES
```
- [ ] **Steps 2 to 4:** Fail, implement, pass (`pytest` on the whole suite).
- [ ] **Step 5:** Commit: `examples: two synthetic patients built through the intake routes`.

### Task 6: The demo app

**Files:**
- Create: `app/streamlit_app.py`, `app/views/__init__.py`, `app/views/patients.py`, `app/views/file.py`, `app/views/imports.py`, `app/views/labs.py`, `app/views/sequencing.py`, `app/views/documents.py`, `app/views/imaging.py`, `app/views/timeline.py`, `app/views/methods.py`, `app/ui.py`, `app/theme.css`, `.streamlit/config.toml`, `app/static/fonts/` (IBM Plex files and `OFL.txt` from MuFFLe++)
- Test: `tests/test_app.py`

**Interfaces:**
- Consumes: the whole library. The store root is the environment variable `TUMORKIT_HOME`, else `./workspace`; an empty store gets the two synthetic patients written into it.
- Adapt from MuFFLe++: `.streamlit/config.toml`, `app/theme.css`, `app/static/fonts/`, and the page order of `app/workbenches/_page.py` (title, what this is, look here first, the main view, details, sources).
- Navigation is by query parameters: `?patient=<id>&view=<file|labs|sequencing|documents|imaging|timeline|import>`, and `?view=methods`. No folder named `pages/`.
- Screens: Patients (table of files with cancer, kind, entries, open alerts; a search box; a New patient form drawn from `form.FORMS["profile"]`; unreadable files listed with the reason from `Store.problems()`). File (profile, a card per workbench from `overview.cards`, the attention queue with each alert's evidence label, rule and threshold source, `DISCLAIMER`). Import (the line "Public or synthetic data only. Text and images are stored as they are.", upload with `detect`, a route chooser, the route's options, a typed-entry tab drawn from `form.FORMS`, a preview of accepted and refused rows before saving, Withdraw an entry with a reason). One view per workbench (a chart or table, the findings with labels, the sources). Timeline (lanes from `timeline.events`, a compare-two-versions picker showing `timeline.diff`). Methods (every workbench's `methods()`, every route with its status and needed package, the placeholder weights).
- Every synthetic file shows "Synthetic" beside its title on every screen. No hackathon or demo wording.

- [ ] **Step 1: Write the failing tests** with `streamlit.testing.v1.AppTest`:

```python
def run(tmp_path, monkeypatch, **query):
    monkeypatch.setenv("TUMORKIT_HOME", str(tmp_path)); at = AppTest.from_file("app/streamlit_app.py", default_timeout=60)
    for k, v in query.items(): at.query_params[k] = v
    return at.run()

def test_the_list_shows_both_synthetic_patients(tmp_path, monkeypatch):
    at = run(tmp_path, monkeypatch); assert not at.exception
    assert "SYN-BREAST-001" in str(at.main) and "SYN-CRC-001" in str(at.main)

@pytest.mark.parametrize("view", ["file", "labs", "sequencing", "documents", "imaging", "timeline", "import"])
@pytest.mark.parametrize("patient", ["SYN-BREAST-001", "SYN-CRC-001"])
def test_every_view_of_both_patients_draws(tmp_path, monkeypatch, view, patient):
    at = run(tmp_path, monkeypatch, patient=patient, view=view); assert not at.exception
    assert "Synthetic" in str(at.main)

def test_methods_names_the_egtm_source_and_the_placeholder_weights(tmp_path, monkeypatch): ...
def test_a_broken_file_is_listed_not_fatal(tmp_path, monkeypatch): ...      # Review Focus 3
def test_an_unknown_patient_or_view_says_so(tmp_path, monkeypatch): ...
```
- [ ] **Steps 2 to 4:** Fail, implement, pass. Also start the app once in WSL on port 8551 and read `http://localhost:8551/?patient=SYN-BREAST-001&view=file` with headless Chromium or `curl` of `/_stcore/health` to confirm it serves.
- [ ] **Step 5:** Report the NOTICE rows. The lead commits: `app: patients, file, import, four workbench views, timeline, methods`.

### Task 7: Docs and CI

**Files:**
- Create: `README.md`, `NOTICE.md`, `CLAUDE.md`, `docs/architecture.md`, `docs/adding-a-route.md`, `docs/adding-a-workbench.md`, `docs/privacy.md`, `docs/hackathon-reuse.md`, `docs/backlog.md`, `.github/workflows/ci.yml`

- [ ] **Step 1:** Write the docs from the code as built: quick start (`pip install -e ".[app,dev]"`, `make test`, `make app`), the two "adding" guides as worked steps checked against a real module, the privacy boundary, the rules on earlier work at hackathons, and the "lift next" list with MuFFLe++ source files (slide map, scan map, note safety, survival model and federation, cohort lookups, review marks).
- [ ] **Step 2:** `NOTICE.md` from the task reports. CI runs `ruff check .` and `pytest` on Python 3.10 and 3.12.
- [ ] **Step 3:** Run the whole suite and `ruff check .`; commit: `docs: README, guides, privacy, backlog, NOTICE and CI`.
