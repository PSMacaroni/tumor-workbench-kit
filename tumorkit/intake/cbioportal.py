"""cBioPortal study files: a whole study read into one relative-dated patient file per patient.

A study is a set of meta files (``key: value`` lines) and the data files they name
(https://docs.cbioportal.org/file-formats/): clinical patient and sample attributes (four ``#``
header rows, then the column names), timeline files (``PATIENT_ID``, ``START_DATE`` and
``STOP_DATE`` in days from diagnosis, ``EVENT_TYPE``) and the mutations as a MAF, read by the
``variants`` route one sample at a time. Copy number, structural variants, expression and the other
profiles are listed as not read yet. Each public study carries its own terms and some forbid
redistribution, so nothing is read until the license is stated. A study's patient id is kept only
as the profile field ``study_patient_id``: each file gets the store's next id when it is saved.
Day 0 is the study's own origin, the diagnosis. docs/cbioportal.md.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field, replace

from tumorkit.intake import (
    Adapter,
    Rejected,
    Result,
    check_size,
    decode,
    ingest,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake import variants as variants_route
from tumorkit.intake.labs_reference import lab_entry
from tumorkit.intake.timeline_csv import treatment_entry
from tumorkit.model import (
    DAYS_PER_MONTH,
    EVENT_TYPES,
    RELATIVE_ANCHOR,
    SAMPLE_TYPES,
    STOP_REASONS,
    Entry,
    PatientFile,
    count,
    new_file,
)

KEY = "cbioportal"
MAX_ID = 64
STAGE_COLUMNS = ("STAGE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "PATHOLOGIC_STAGE", "CLINICAL_STAGE")
CLINICAL_COLUMNS = ("PATIENT_ID", "SAMPLE_ID", "SEX", "GENDER", "AGE", "CANCER_TYPE",
                    "CANCER_TYPE_DETAILED", "OS_STATUS", "OS_MONTHS", *STAGE_COLUMNS)
TIMELINE_NEEDS = ("PATIENT_ID", "START_DATE", "STOP_DATE", "EVENT_TYPE")
# the profiles a later version will read (genetic_alteration_type in the meta file)
NOT_READ_YET = {"COPY_NUMBER_ALTERATION": "copy number",
                "STRUCTURAL_VARIANT": "structural variants", "FUSION": "fusions",
                "MRNA_EXPRESSION": "expression", "METHYLATION": "methylation",
                "PROTEIN_LEVEL": "protein levels", "GENERIC_ASSAY": "generic assays"}
# a timeline's EVENT_TYPE to the kit's kind; any other event type is an event
EVENT_KINDS = {"TREATMENT": "treatment", "LAB_TEST": "lab", "IMAGING": "imaging",
               "STATUS": "event", "SURGERY": "procedure", "SPECIMEN": "procedure",
               "SAMPLE_ACQUISITION": "procedure", "SEQUENCING": "procedure"}
SAMPLE_EVENTS = ("SPECIMEN", "SAMPLE_ACQUISITION", "SEQUENCING")  # rows that date a sample
NAME_COLUMNS = {"TREATMENT": ("AGENT", "SUBTYPE", "TREATMENT_TYPE"), "LAB_TEST": ("TEST",),
                "IMAGING": ("DIAGNOSTIC_TYPE_DETAILED", "DIAGNOSTIC_TYPE"), "STATUS": ("STATUS",),
                "SURGERY": ("SUBTYPE",)}
# columns a row's own fields come from; NAME, NOTE, DRUGS, INTENT, LINE, STOPPED_FOR, UNIT, LOW,
# HIGH and TYPE are the kit's own, written by export_cbioportal so a study reads back the same
COMMON = {"PATIENT_ID", "START_DATE", "STOP_DATE", "EVENT_TYPE", "NAME", "NOTE", "STYLE_SHAPE",
          "STYLE_COLOR"}
FIELDS = {"treatment": {"AGENT", "DRUGS", "INTENT", "LINE", "STOPPED_FOR"},
          "lab": {"TEST", "RESULT", "UNIT", "LOW", "HIGH"},
          "imaging": {"DIAGNOSTIC_TYPE", "DIAGNOSTIC_TYPE_DETAILED", "RESULT"},
          "event": {"STATUS", "TYPE"}, "procedure": set()}
WITH_NOTE = ("treatment", "procedure", "event")  # kinds whose other columns become the note
_DAY = re.compile(r"[+-]?[0-9]{1,6}")
_RELATIVE = PatientFile(id="study", title="study", cancer="any", dates="relative",
                        anchor=RELATIVE_ANCHOR)  # resolves day offsets; never saved
DIAGNOSIS_NOTE = "day 0 of the study's timeline: cBioPortal counts days from the diagnosis"


@dataclass
class StudyPatient:
    """One patient of a study: a ``Result`` per kind of data, in the order they are saved."""
    study_id: str                                  # the study's PATIENT_ID, kept in the profile
    results: dict = field(default_factory=dict)    # "clinical", "timeline", "mutations" -> Result

    @property
    def profile(self) -> dict:
        clinical = self.results.get("clinical")
        return dict(clinical.profile) if clinical else {}

    @property
    def rejected(self) -> list:
        return [r for res in self.results.values() for r in res.rejected]


@dataclass
class Study:
    license: str = ""
    study_id: str = ""        # cancer_study_identifier in meta_study.txt
    name: str = ""
    cancer: str = ""
    patients: dict = field(default_factory=dict)   # the study's patient id -> StudyPatient
    rejected: list = field(default_factory=list)   # files and rows no patient file takes
    notes: list = field(default_factory=list)      # files not read, columns ignored
    unusable: str = ""        # why nothing can be saved; empty when the study can be
    saved: list = field(default_factory=list)      # what the last save did, for the person


def _tsv(*rows) -> bytes:
    return ("\n".join("\t".join(r) for r in rows) + "\n").encode()


def _meta(*pairs) -> bytes:
    return "".join(f"{k}: {v}\n" for k, v in pairs).encode()


_ID = ("cancer_study_identifier", "synthetic_mini_study")
_TL = ("PATIENT_ID", "START_DATE", "STOP_DATE", "EVENT_TYPE")
EXAMPLE = {  # a hand-written synthetic study: three made-up patients, no real record
    "meta_study.txt": _meta(
        ("type_of_cancer", "breast"), _ID,
        ("name", "Synthetic mini-study (written by hand, no real patient)"),
        ("description", "Three synthetic patients written by hand for the Tumor Workbench Kit."),
        ("add_global_case_list", "true")),
    "meta_clinical_patient.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                       ("datatype", "PATIENT_ATTRIBUTES"),
                                       ("data_filename", "data_clinical_patient.txt")),
    "data_clinical_patient.txt": _tsv(
        ("#Patient Identifier", "Sex", "Age at Diagnosis", "Stage", "Overall Survival Status",
         "Overall Survival (Months)", "Synthetic Note"),
        ("#Patient identifier", "Sex", "Age at diagnosis in years", "Stage as recorded",
         "Overall survival status", "Months from diagnosis", "A column the kit does not read"),
        ("#STRING", "STRING", "NUMBER", "STRING", "STRING", "NUMBER", "STRING"),
        ("#1", "1", "1", "1", "1", "1", "0"),
        ("PATIENT_ID", "SEX", "AGE", "STAGE", "OS_STATUS", "OS_MONTHS", "SYNTHETIC_NOTE"),
        ("SYNTH-P1", "Female", "54", "Stage IIA", "0:LIVING", "24.0", "written by hand"),
        ("SYNTH-P2", "Female", "61", "Stage IV", "1:DECEASED", "17.97", "written by hand"),
        ("SYNTH-P3", "Male", "NA", "[Not Available]", "0:LIVING", "6.5", "written by hand")),
    "meta_clinical_sample.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                      ("datatype", "SAMPLE_ATTRIBUTES"),
                                      ("data_filename", "data_clinical_sample.txt")),
    "data_clinical_sample.txt": _tsv(
        ("#Patient Identifier", "Sample Identifier", "Cancer Type", "Cancer Type Detailed"),
        ("#Patient identifier", "Sample identifier", "Cancer type", "Cancer type detailed"),
        ("#STRING", "STRING", "STRING", "STRING"), ("#1", "1", "1", "1"),
        ("PATIENT_ID", "SAMPLE_ID", "CANCER_TYPE", "CANCER_TYPE_DETAILED"),
        ("SYNTH-P1", "SYNTH-P1-T1", "Breast Cancer", "Invasive ductal carcinoma (synthetic)"),
        ("SYNTH-P2", "SYNTH-P2-T1", "Breast Cancer", "Invasive lobular carcinoma (synthetic)"),
        ("SYNTH-P2", "SYNTH-P2-T2", "Breast Cancer", "Invasive lobular carcinoma (synthetic)"),
        ("SYNTH-P3", "SYNTH-P3-T1", "Breast Cancer", "Invasive ductal carcinoma (synthetic)")),
    "meta_timeline_treatment.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                         ("datatype", "TIMELINE"),
                                         ("data_filename", "data_timeline_treatment.txt")),
    "data_timeline_treatment.txt": _tsv(
        (*_TL, "TREATMENT_TYPE", "SUBTYPE", "AGENT"),
        ("SYNTH-P1", "20", "140", "TREATMENT", "Medical Therapy", "Chemo", "Paclitaxel"),
        ("SYNTH-P1", "160", "", "TREATMENT", "Medical Therapy", "Hormone", "Letrozole"),
        ("SYNTH-P2", "15", "170", "TREATMENT", "Medical Therapy", "Chemo", "Capecitabine")),
    "meta_timeline_labs.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                    ("datatype", "TIMELINE"),
                                    ("data_filename", "data_timeline_labs.txt")),
    "data_timeline_labs.txt": _tsv(
        (*_TL, "TEST", "RESULT", "UNIT"),
        ("SYNTH-P1", "10", "", "LAB_TEST", "CA 15-3", "44", "U/mL"),
        ("SYNTH-P1", "120", "", "LAB_TEST", "CA 15-3", "28", "U/mL"),
        ("SYNTH-P2", "12", "", "LAB_TEST", "CA 15-3", "90", "U/mL")),
    "meta_timeline_imaging.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                       ("datatype", "TIMELINE"),
                                       ("data_filename", "data_timeline_imaging.txt")),
    "data_timeline_imaging.txt": _tsv(
        (*_TL, "DIAGNOSTIC_TYPE", "DIAGNOSTIC_TYPE_DETAILED", "RESULT", "SOURCE"),
        ("SYNTH-P1", "5", "", "IMAGING", "CT", "CT chest abdomen pelvis", "No distant disease",
         "synthetic"),
        ("SYNTH-P2", "180", "", "IMAGING", "CT", "CT chest", "New liver lesions", "synthetic")),
    "meta_timeline_events.txt": _meta(_ID, ("genetic_alteration_type", "CLINICAL"),
                                      ("datatype", "TIMELINE"),
                                      ("data_filename", "data_timeline_events.txt")),
    "data_timeline_events.txt": _tsv(
        (*_TL, "STATUS", "SUBTYPE", "SAMPLE_ID", "SPECIMEN_SITE", "SPECIMEN_TYPE"),
        ("SYNTH-P1", "3", "", "SURGERY", "", "Lumpectomy", "", "", ""),
        ("SYNTH-P1", "3", "", "SPECIMEN", "", "", "SYNTH-P1-T1", "Breast", "tissue"),
        ("SYNTH-P2", "185", "", "STATUS", "Progression", "", "", "", ""),
        ("SYNTH-P2", "190", "", "SEQUENCING", "", "", "SYNTH-P2-T2", "Liver", "tissue"),
        ("SYNTH-P3", "30", "", "STATUS", "Clinic review", "", "", "", "")),
    "meta_mutations.txt": _meta(_ID, ("genetic_alteration_type", "MUTATION_EXTENDED"),
                                ("datatype", "MAF"), ("stable_id", "mutations"),
                                ("show_profile_in_analysis_tab", "true"),
                                ("profile_name", "Mutations"),
                                ("profile_description", "Synthetic mutations written by hand."),
                                ("data_filename", "data_mutations.txt")),
    "data_mutations.txt": _tsv(
        ("#version 2.4 (synthetic, written by hand)",),
        ("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "HGVSp_Short",
         "t_ref_count", "t_alt_count"),
        ("PIK3CA", "Missense_Mutation", "SYNTH-P1-T1", "p.H1047R", "120", "40"),
        ("GATA3", "Silent", "SYNTH-P1-T1", "p.P409=", "80", "20"),
        ("TP53", "Nonsense_Mutation", "SYNTH-P2-T1", "p.R213*", "60", "30"),
        ("ESR1", "Missense_Mutation", "SYNTH-P2-T2", "p.Y537S", "150", "18")),
    "meta_cna.txt": _meta(_ID, ("genetic_alteration_type", "COPY_NUMBER_ALTERATION"),
                          ("datatype", "DISCRETE"), ("stable_id", "cna"),
                          ("show_profile_in_analysis_tab", "true"), ("profile_name", "Copy number"),
                          ("profile_description", "Synthetic copy number written by hand."),
                          ("data_filename", "data_cna.txt")),
    "data_cna.txt": _tsv(("Hugo_Symbol", "SYNTH-P1-T1", "SYNTH-P2-T1"), ("ERBB2", "2", "0")),
}


def _missing(value: str) -> bool:
    """A value that states nothing: empty, NA, or a bracketed code such as [Not Available]."""
    return value.upper() in ("", "NA", "N/A") or (value.startswith("[") and value.endswith("]"))


def _v(row: dict, column: str) -> str:
    value = row.get(column, "")
    return "" if _missing(value) else value


def _lines(name: str, data, study: Study) -> list[str] | None:
    try:
        check_size(data)
    except ValueError as err:
        study.rejected.append(Rejected(name[:40], str(err)))
        return None
    return decode(bytes(data)).replace("\r\n", "\n").replace("\r", "\n").split("\n")


def _cells(line: str, width: int | None = None) -> list[str]:
    """A TSV line's cells, stripped; empty cells past ``width`` (trailing tabs) are dropped."""
    cells = [c.strip() for c in line.split("\t")]
    while len(cells) > (width or 1) and cells[-1] == "":
        cells.pop()
    return cells


def _table(lines: list[str]) -> tuple[list[str], list[tuple[int, dict]], int, list]:
    """(upper-case column names, [(line number, row)], the ``#`` rows before the header, [(line
    number, reason)] for rows whose cells do not match the header: a stray tab shifts every column
    after it, so such a row is refused, never read shifted)."""
    header, rows, comments, bad = None, [], 0, []
    for n, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        if header is None:
            if line.startswith("#"):
                comments += 1
            else:
                header = [c.upper() for c in _cells(line)]
            continue
        cells = _cells(line, len(header))
        if len(cells) != len(header):
            bad.append((n, f"the row has {len(cells)} cells, the header {len(header)}"))
            continue
        rows.append((n, dict(zip(header, cells, strict=True))))
    return header or [], rows, comments, bad


def _listed(names) -> str:
    names = list(names)
    return ", ".join(n[:40] for n in names[:12]) + (f" and {len(names) - 12} more"
                                                     if len(names) > 12 else "")


def _patient_id(value: str) -> str:
    """The id as given, or ValueError: a study's id is kept, so it must be short plain text."""
    if not value:
        raise ValueError("no PATIENT_ID")
    if len(value) > MAX_ID or not value.isprintable():
        raise ValueError(f"PATIENT_ID {value[:40]!r} is not a plain id of at most {MAX_ID} "
                         "characters")
    return value


def _day(row: dict, column: str) -> str:
    """The ISO date ``row[column]`` days after day 0, or ValueError naming the column."""
    text = row.get(column, "")
    if not _DAY.fullmatch(text):
        raise ValueError(f"{column} {text[:40]!r} is not a whole number of days")
    return resolve_when(_RELATIVE, day=text)


def _event_type(row: dict) -> str:
    return "_".join(row.get("EVENT_TYPE", "").upper().split())


def _one_of(value: str, allowed: tuple, column: str) -> str:
    word = " ".join(value.lower().split())
    if word not in allowed:
        raise ValueError(f"{column} {value[:40]!r} is not one of {', '.join(allowed)}")
    return word


def _timeline_entry(row: dict, source: str) -> tuple[Entry, set]:
    """One timeline row as an entry, and the columns it did not read (lab and imaging rows; the
    other kinds keep them in their note). Raises ValueError with the reason a row is refused."""
    etype = _event_type(row)
    if not etype:
        raise ValueError("no EVENT_TYPE")
    kind = EVENT_KINDS.get(etype, "event")
    start = _day(row, "START_DATE")
    stop = _day(row, "STOP_DATE") if row.get("STOP_DATE") else None
    if stop and stop < start:
        raise ValueError(f"STOP_DATE {row['STOP_DATE'][:40]} is before START_DATE "
                         f"{row['START_DATE'][:40]}")
    # the name: the kit's NAME column, else the event type's first column that states one
    used = "" if _v(row, "NAME") else next(
        (c for c in NAME_COLUMNS.get(etype, ()) if _v(row, c)), "")
    name = _v(row, "NAME") or _v(row, used) or etype.replace("_", " ").capitalize()
    consumed = COMMON | FIELDS[kind] | {used}
    rest = {c: _v(row, c) for c in row if c not in consumed and _v(row, c)}
    note = "; ".join(x for x in (_v(row, "NOTE"),
                                 "; ".join(f"{c}: {v}" for c, v in rest.items())) if x)
    if kind == "treatment":
        extra: dict = {}
        if "DRUGS" in row:  # the kit's own column: names separated by ;
            drugs = [d.strip() for d in _v(row, "DRUGS").split(";") if d.strip()]
        else:
            drugs = [_v(row, "AGENT")] if _v(row, "AGENT") else []
        if drugs:
            extra["drugs"] = drugs
        if _v(row, "LINE"):
            if not re.fullmatch(r"[0-9]{1,3}", row["LINE"]) or int(row["LINE"]) < 1:
                raise ValueError(f"LINE {row['LINE'][:40]!r} is not a whole number from 1 to 999")
            extra["line"] = int(row["LINE"])
        if _v(row, "STOPPED_FOR"):
            extra["stopped_for"] = _one_of(row["STOPPED_FOR"], STOP_REASONS, "STOPPED_FOR")
        entry = treatment_entry(name, start, stop, intent=_v(row, "INTENT"), note=note,
                                source=source)
        return replace(entry, details={**entry.details, **extra}), set()
    if kind == "lab":
        if not _v(row, "RESULT"):
            raise ValueError("no RESULT")
        low, high = _v(row, "LOW") or None, _v(row, "HIGH") or None
        entry = lab_entry(_v(row, "TEST") or _v(row, "NAME"), row["RESULT"], _v(row, "UNIT"),
                          low=low, high=high, date=start, source=source)
        return replace(entry, end_date=stop), set(rest)
    if kind == "imaging":
        result = _v(row, "RESULT")
        return Entry(kind="imaging", name=name, result=result, date=start, end_date=stop,
                     workbench="imaging", source=source,
                     details={"modality": _v(row, "DIAGNOSTIC_TYPE") or None,
                              "description": _v(row, "DIAGNOSTIC_TYPE_DETAILED") or None,
                              "text": result}), set(rest)
    details = {"note": note}
    if kind == "event":
        if "TYPE" in row:  # the kit's own column; when present, no word is read as a type
            if _v(row, "TYPE"):
                details["type"] = _one_of(row["TYPE"], EVENT_TYPES, "TYPE")
        else:  # a status or event type that is exactly one of the kit's event types
            word = (_v(row, "STATUS") if etype == "STATUS" else etype.replace("_", " ")).lower()
            if " ".join(word.split()) in EVENT_TYPES:
                details["type"] = " ".join(word.split())
    return Entry(kind=kind, name=name, result=note, date=start, end_date=stop, source=source,
                 details=details), set()


def _sample_info(row: dict, start: str) -> dict:
    info = {"date": start}
    if _v(row, "SPECIMEN_SITE"):
        info["site"] = row["SPECIMEN_SITE"]
    kind = _v(row, "SPECIMEN_TYPE").lower()
    if kind in SAMPLE_TYPES:  # absent means not stated, never tissue
        info["sample_type"] = kind
    return info


def _vital(value: str) -> str | None:
    word = value.upper().replace(" ", "")
    return {"1:DECEASED": "deceased", "DECEASED": "deceased", "0:LIVING": "living",
            "LIVING": "living"}.get(word)


def _clinical(attrs: dict, rejected: list, source: str, typed: set) -> Result:
    """The profile fields and the events the clinical attributes state. ``attrs`` maps a column
    to (value, file, line); ``typed`` holds the event types the timeline states already."""
    out = Result(rejected=list(rejected))

    def get(*columns):
        return next((attrs[c] for c in columns if c in attrs), None)

    def refuse(item, reason):
        out.rejected.append(Rejected(f"{item[1][:40]} row {item[2]}", reason))

    if x := get("SEX", "GENDER"):
        out.profile["sex"] = x[0].lower()
    if x := get("AGE"):
        try:
            age = float(x[0])
        except ValueError:
            age = math.nan
        if math.isfinite(age) and 0 <= age <= 150:
            out.profile["age_at_diagnosis"] = int(age) if age.is_integer() else age
        else:
            refuse(x, f"AGE {x[0][:40]!r} is not an age in years")
    if x := get("CANCER_TYPE_DETAILED", "CANCER_TYPE"):
        out.profile["diagnosis"] = x[0]
    if x := get(*STAGE_COLUMNS):
        out.profile["stage"] = x[0]
    if "diagnosis" not in typed:
        out.entries.append(Entry(kind="event", name="Diagnosis", result=DIAGNOSIS_NOTE,
                                 date=RELATIVE_ANCHOR, source=source,
                                 details={"note": DIAGNOSIS_NOTE, "type": "diagnosis"}))
    status, months, vital = get("OS_STATUS"), get("OS_MONTHS"), None
    if status:
        vital = _vital(status[0])
        if vital is None:
            refuse(status, f"OS_STATUS {status[0][:40]!r} is not 0:LIVING or 1:DECEASED")
        else:
            out.profile["vital_status"] = vital
    if not vital:
        return out
    when = None
    if months:
        try:
            m = float(months[0])
            if not math.isfinite(m) or m < 0:
                raise ValueError
            when = resolve_when(_RELATIVE, month=m)
        except ValueError:
            refuse(months, f"OS_MONTHS {months[0][:40]!r} is not a number of months from 0")
    what = "death" if vital == "deceased" else "last contact"
    if what in typed:
        out.notes.append(f"OS_STATUS's {what} is in the timeline as well: kept once, from "
                         "the timeline")
    elif when is not None:
        note = (f"OS_STATUS {status[0]}, OS_MONTHS {months[0]} (months from diagnosis, "
                f"{DAYS_PER_MONTH} days a month)")
        out.entries.append(Entry(kind="event", name=what.capitalize(), result=note, date=when,
                                 source=f"{KEY}: {status[1]}",
                                 details={"note": note, "type": what}))
    elif what == "death":  # a known death stays a death: undated, so survival gives a reason
        note = f"OS_STATUS {status[0]}, no usable OS_MONTHS: the date of death is not known"
        out.entries.append(Entry(kind="event", name="Death", result=note, date=None,
                                 source=f"{KEY}: {status[1]}",
                                 details={"note": note, "type": "death"}))
    return out


def _renumber(text: str, base: str, numbers: list[int]) -> str:
    """A row number of a one-sample MAF (header on line 1) as the line of the study's MAF."""
    def back(m):
        k = int(m.group(1)) - 2
        return f"row {numbers[k]}" if 0 <= k < len(numbers) else m.group()
    return re.sub(r"\brow (\d+)", back, text)


def _maf_by_sample(name: str, lines: list[str], study: Study, samples: dict) -> dict:
    """sample id -> (the MAF of that sample alone, the study MAF's line number of each row). A
    MAF with t_ref_count and t_alt_count but no t_depth gets t_depth, their sum. A row with more
    cells than the header is refused; a shorter one is padded (MAF writers drop trailing cells)."""
    body = [(n, ln) for n, ln in enumerate(lines, start=1) if ln.strip() and ln[0] != "#"]
    head = _cells(body[0][1]) if body else []
    if "Tumor_Sample_Barcode" not in head:
        study.rejected.append(Rejected(name[:40], "no Tumor_Sample_Barcode column: a cBioPortal "
                                                  "MAF names each row's sample"))
        return {}
    col = head.index("Tumor_Sample_Barcode")
    depth = "t_depth" not in head and {"t_ref_count", "t_alt_count"} <= set(head)
    ref, alt = (head.index("t_ref_count"), head.index("t_alt_count")) if depth else (0, 0)
    header = "\t".join(head + (["t_depth"] if depth else []))
    out: dict = {}
    for n, line in body[1:]:
        cells = _cells(line, len(head))
        if len(cells) > len(head):  # a stray tab: every later column would shift
            study.rejected.append(Rejected(f"{name[:40]} row {n}", f"the row has {len(cells)} "
                                           f"cells, the header {len(head)}"))
            continue
        cells += [""] * (len(head) - len(cells))  # a MAF writer may leave trailing cells out
        sid = cells[col]
        if sid not in samples:
            study.rejected.append(Rejected(f"{name[:40]} row {n}", f"sample {sid[:40]!r} is not "
                                           "in the sample file" if sid else
                                           "no Tumor_Sample_Barcode"))
            continue
        if depth:
            r, a = cells[ref], cells[alt]
            cells.append(str(int(r) + int(a)) if r.isdigit() and a.isdigit() else "")
        rows, numbers = out.setdefault(sid, ([header], []))
        rows.append("\t".join(cells))
        numbers.append(n)
    return out


def read_study(files, *, license, cancer=None) -> Study:
    """A study from ``files`` (file name -> bytes). Nothing is read without ``license``, the text
    of the terms the study carries; ``cancer`` is the kit's name for it (else type_of_cancer)."""
    terms = license.strip() if isinstance(license, str) else ""
    if not terms:
        return Study(unusable="no license stated: each public study carries its own terms and "
                              "some forbid redistribution, so nothing is read until they are "
                              "stated (copy them from the study's page)")
    study = Study(license=terms)
    if not isinstance(files, dict) or not files:
        study.unusable = "no files given"
        return study
    named: dict = {}
    for key, data in files.items():
        if not isinstance(key, str) or not key.strip():
            study.rejected.append(Rejected("a file", "its name is not text"))
            continue
        base = os.path.basename(key.replace("\\", "/"))
        if base in named:
            study.rejected.append(Rejected(base[:40], "two files have this name"))
            continue
        named[base] = data

    clinical: dict = {"patient": [], "sample": []}
    timelines, mafs, claimed, study_meta = [], [], set(), {}
    for base in sorted(named):
        if not base.startswith("meta_"):
            continue
        claimed.add(base)
        lines = _lines(base, named[base], study)
        if lines is None:
            continue
        meta = {k.strip().lower(): v.strip() for k, sep, v in (ln.partition(":") for ln in lines)
                if sep and k.strip()}
        gat, datatype = meta.get("genetic_alteration_type", "").upper(), meta.get("datatype", "")
        if not gat and ("type_of_cancer" in meta or base == "meta_study.txt"):
            study_meta = study_meta or meta
            continue
        data_name = os.path.basename(meta.get("data_filename", "").replace("\\", "/"))
        if gat in NOT_READ_YET:
            study.notes.append(f"not read yet: {data_name or base} ({NOT_READ_YET[gat]}, "
                               f"{gat.lower()})")
            claimed.add(data_name)
            continue
        target = {("CLINICAL", "PATIENT_ATTRIBUTES"): clinical["patient"],
                  ("CLINICAL", "SAMPLE_ATTRIBUTES"): clinical["sample"],
                  ("CLINICAL", "TIMELINE"): timelines}.get((gat, datatype.upper()))
        if gat == "MUTATION_EXTENDED":
            target = mafs
        if target is None:
            study.notes.append(f"not read: {base[:40]} ({gat or 'no genetic_alteration_type'}"
                               f"{', ' + datatype[:40] if datatype else ''})")
            claimed.add(data_name)
            continue
        if not data_name:
            study.notes.append(f"{base[:40]} names no data_filename")
        elif data_name not in named:
            study.notes.append(f"{base[:40]} names {data_name[:40]}, which is not among the files")
        else:
            claimed.add(data_name)
            target.append(data_name)
    if study_meta:
        study.study_id = study_meta.get("cancer_study_identifier", "")[:MAX_ID]
        study.name = study_meta.get("name", "")[:120]
    else:
        study.notes.append("no meta_study.txt: the study's id, name and type of cancer are not "
                           "known")
    given = cancer.strip().lower()[:MAX_ID] if isinstance(cancer, str) else ""
    stated = study_meta.get("type_of_cancer", "").strip().lower()[:MAX_ID]
    study.cancer = given or ("" if stated == "mixed" else stated)
    unread = [b for b in sorted(named) if b not in claimed]
    lists = [b for b in unread if isinstance(named[b], (bytes, bytearray, memoryview))
             and b"case_list_ids:" in bytes(named[b][:65536])]
    if lists:
        study.notes.append(f"case lists not read (the samples come from the clinical files): "
                           f"{_listed(lists)}")
    others = [b for b in unread if b not in lists]
    if others:
        study.notes.append(f"not read: {_listed(others)} (no meta file names them; cBioPortal "
                           "reads a data file through its meta file)")

    # the clinical files: patients in the order they first appear, each with its attributes
    patients: dict = {}      # study patient id -> {"attrs": {column: (value, file, line)}, ...}
    samples: dict = {}       # sample id -> study patient id
    for which in ("patient", "sample"):
        for base in clinical[which]:
            lines = _lines(base, named[base], study)
            if lines is None:
                continue
            header, rows, comments, bad = _table(lines)
            if comments != 4:
                study.notes.append(f"{base[:40]}: {comments} '#' header rows where cBioPortal's "
                                   "format has four; the columns were read anyway")
            need = ("PATIENT_ID", "SAMPLE_ID") if which == "sample" else ("PATIENT_ID",)
            if [c for c in need if c not in header]:
                study.rejected.append(Rejected(base[:40], f"no {' or '.join(need)} column"))
                continue
            study.rejected += [Rejected(f"{base[:40]} row {n}", why) for n, why in bad]
            ignored = [c for c in header if c and c not in CLINICAL_COLUMNS]
            if ignored:
                study.notes.append(f"{base[:40]}: columns not read: {_listed(ignored)}")
            seen: dict = {}
            for n, row in rows:
                try:
                    pid = _patient_id(row.get("PATIENT_ID", ""))
                except ValueError as err:
                    study.rejected.append(Rejected(f"{base[:40]} row {n}", str(err)))
                    continue
                p = patients.setdefault(pid, {"attrs": {}, "rejected": [], "source": base})
                if which == "sample":
                    sid = row.get("SAMPLE_ID", "")
                    problem = ("no SAMPLE_ID" if not sid else
                               f"SAMPLE_ID {sid[:40]!r} repeats row {seen[sid]}" if sid in seen
                               else f"SAMPLE_ID {sid[:40]!r} is not a plain id of at most "
                                    f"{MAX_ID} characters"
                               if len(sid) > MAX_ID or not sid.isprintable() else "")
                    key = sid
                else:
                    problem, key = (f"PATIENT_ID repeats row {seen[pid]}" if pid in seen
                                    else ""), pid
                if problem:
                    p["rejected"].append(Rejected(f"{base[:40]} row {n}", problem))
                    continue
                seen[key] = n
                if which == "sample":
                    samples[key] = pid
                for c in CLINICAL_COLUMNS[2:]:
                    if _v(row, c) and c not in p["attrs"]:
                        p["attrs"][c] = (row[c], base, n)

    # the mutations, one MAF per sample
    by_sample: dict = {}
    for base in mafs:
        lines = _lines(base, named[base], study)
        if lines is not None:
            for sid, (rows, numbers) in _maf_by_sample(base, lines, study, samples).items():
                by_sample.setdefault(sid, []).append((base, rows, numbers))

    # the timeline; a SEQUENCING row of a sequenced sample dates that sample's entry
    timeline: dict = {}
    dated: dict = {"SEQUENCING": {}, "OTHER": {}}
    for base in timelines:
        lines = _lines(base, named[base], study)
        if lines is None:
            continue
        header, rows, _, bad = _table(lines)
        missing = [c for c in TIMELINE_NEEDS if c not in header]
        if missing:
            study.rejected.append(Rejected(base[:40], f"no {', '.join(missing)} column (a "
                                           f"timeline file needs {', '.join(TIMELINE_NEEDS)})"))
            continue
        study.rejected += [Rejected(f"{base[:40]} row {n}", why) for n, why in bad]
        unread_columns: set = set()
        for n, row in rows:
            pid = row.get("PATIENT_ID", "")
            if pid not in patients:
                study.rejected.append(Rejected(f"{base[:40]} row {n}", f"patient {pid[:40]!r} is "
                                               "not in the clinical files" if pid else
                                               "no PATIENT_ID"))
                continue
            res = timeline.setdefault(pid, Result())
            etype, sid = _event_type(row), row.get("SAMPLE_ID", "")
            try:
                if etype in SAMPLE_EVENTS and sid in by_sample and samples.get(sid) == pid:
                    slot = "SEQUENCING" if etype == "SEQUENCING" else "OTHER"
                    dated[slot].setdefault(sid, _sample_info(row, _day(row, "START_DATE")))
                    if slot == "SEQUENCING":
                        continue
                entry, unread = _timeline_entry(row, f"{KEY}: {base}")
            except ValueError as err:
                res.rejected.append(Rejected(f"{base[:40]} row {n}", str(err)))
                continue
            res.entries.append(entry)
            unread_columns |= unread
        if unread_columns:
            study.notes.append(f"{base[:40]}: columns not read on lab and imaging rows: "
                               f"{_listed(sorted(unread_columns))}")

    mutations: dict = {}
    for sid, parts in by_sample.items():
        res = mutations.setdefault(samples[sid], Result())
        info = dated["SEQUENCING"].get(sid) or dated["OTHER"].get(sid) or {}
        for base, rows, numbers in parts:
            got = variants_route.read("\n".join(rows).encode(), filename=base, sample=sid)
            res.rejected += [Rejected(f"{base[:40]} {_renumber(r.what, base, numbers)}"
                                      if r.what.startswith("row ") else r.what[:40],
                                      _renumber(r.reason, base, numbers)) for r in got.rejected]
            res.entries += [replace(e, date=info.get("date"), source=f"{KEY}: {base}",
                                    details={**e.details, **{k: info[k] for k in
                                                             ("site", "sample_type") if k in info}})
                            for e in got.entries]

    for pid, p in patients.items():
        typed = {e.details.get("type") for e in timeline.get(pid, Result()).entries
                 if e.kind == "event"}
        results = {"clinical": _clinical(p["attrs"], p["rejected"], f"{KEY}: {p['source']}",
                                         typed)}
        for label, res in (("timeline", timeline.get(pid)), ("mutations", mutations.get(pid))):
            if res is not None and (res.entries or res.rejected):
                results[label] = res
        study.patients[pid] = StudyPatient(pid, results)
    if not study.patients:
        study.unusable = ("no patient found: no clinical patient or sample file was read"
                          if not clinical["patient"] + clinical["sample"] else
                          "no patient found: the clinical files hold no patient rows")
    elif not study.cancer:
        study.unusable = ("say which cancer the study is: meta_study.txt gives "
                          + ("'mixed'" if stated == "mixed" else "no type_of_cancer"))
    return study


def already(study: Study, store) -> dict[str, str]:
    """The study's patients that are files in ``store`` already (the same ``study`` and
    ``study_patient_id`` in the profile): study patient id -> file id. A file that cannot be read
    is skipped (``Store.problems`` reports it). A study with no id recognises nothing: its
    patient ids alone could be another study's."""
    out: dict = {}
    if not study.study_id:
        return out
    for file_id in store.ids():
        try:
            profile = store.load(file_id).profile
        except (KeyError, ValueError, OSError):
            continue
        pid = profile.get("study_patient_id")
        if (isinstance(pid, str) and pid in study.patients and pid not in out
                and profile.get("study", "") == study.study_id):
            out[pid] = file_id
    return out


KINDS = ("public", "synthetic")  # what a study's files may be: real public data, or made up
NO_STUDY_ID = ("this study has no id (no cancer_study_identifier in meta_study.txt), so patients "
               "saved before cannot be recognised: importing it twice makes a second set")


def save(study: Study, store, *, author: str = "", kind: str = "public") -> list[str]:
    """One new file per patient (relative dates, the study's license in the profile), one
    version per result; the new ids. A patient that is a file already (``already``) is left
    out. Nothing is written for an unusable study (``unusable`` says why), every file is built
    before the first is saved, and ``study.saved`` says what was saved, skipped or stopped."""
    if kind not in KINDS:  # the caller's argument, not outside input
        raise ValueError(f"kind: {kind!r} is not one of {', '.join(KINDS)}")
    if not isinstance(study, Study) or study.unusable or not study.patients:
        return []
    if not isinstance(study.license, str) or not study.license.strip():
        study.unusable = "no license stated: a study is saved only with its terms"
        return []
    study.saved = []
    label = study.name or study.study_id or "cBioPortal study"
    known = already(study, store)
    if known:
        study.saved.append(f"{len(known)} of these patients are already files "
                           f"({_listed(known.values())}): left out")
    elif not study.study_id:
        study.saved.append(NO_STUDY_ID)
    built, repeats = [], 0
    try:
        for k, p in enumerate(study.patients.values(), start=1):
            if p.study_id in known:
                continue
            profile = {"study_patient_id": p.study_id, "license": study.license}
            if study.study_id:
                profile["study"] = study.study_id
            f = new_file("new", f"{label}: patient {k}", study.cancer, kind=kind,
                         dates="relative", profile=profile, author=author)
            for what, res in p.results.items():
                f, same = ingest(f, res, f"cBioPortal study {study.study_id or label}: {what}",
                                 author)
                repeats += len(same)
            built.append((p.study_id, f))
    except ValueError as err:  # a value a patient file refuses
        study.unusable = f"a patient file could not be built: {str(err)[:200]}"
        return []
    if repeats:
        study.saved.append(f"{count(repeats, 'row repeats', 'rows repeat')} an entry of the same "
                           "patient exactly: left out")
    ids: list = []
    for pid, f in built:
        f = replace(f, id=store.next_id())
        try:
            store.save(f)
        except OSError as err:  # a disk full or a folder not writable: say how far it got
            done = f": {ids[0]} to {ids[-1]}" if ids else ""
            study.saved.append(f"saved {len(ids)} of {len(built)}{done}; stopped at patient "
                               f"{pid[:40]}: {str(err)[:120]}")
            return ids
        ids.append(f.id)
    return ids


def read(data, *, filename="", file=None) -> Result:
    """A single study file: refused, with a note that a study is read with its files together."""
    out = refused(str(filename)[:40], "one file of a cBioPortal study: a study is read with all "
                                      "its files together (the meta files and the data files "
                                      "they name)")
    out.notes.append("Open Import with no patient open (from the patient list) and choose every "
                     "file of the study at once.")
    return out


def _accepts(name: str, head: bytes) -> bool:
    base = os.path.basename(name.replace("\\", "/")).lower()
    return (bool(re.fullmatch(r"(meta|data)_[a-z0-9_]+\.txt", base))
            or head.startswith(b"cancer_study_identifier:") or b"\ncancer_study_identifier:" in head
            or (head.startswith(b"#") and b"\nPATIENT_ID\t" in head))


ADAPTER = register(Adapter(
    KEY, "cBioPortal study file", _accepts, read,
    about="one file of a cBioPortal study; a whole study (meta, clinical, timeline and mutation "
          "files) is read together from Import with no patient open, one new file per patient"))
