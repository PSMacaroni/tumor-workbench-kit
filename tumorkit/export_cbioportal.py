"""Patient files out in cBioPortal's study layout, which the kit reads back. This is not a study
a cBioPortal instance will load as written: its MAF needs NCBI_Build, Chromosome, Start_Position,
End_Position, Reference_Allele and Tumor_Seq_Allele2, and the kit keeps no genomic positions or
alleles; and meta_study's type_of_cancer must be an OncoTree code, where the kit writes its own
cancer name.

The files: the meta files, the clinical patient and sample files, one timeline file per kind of
entry, the mutations as a MAF and the sequenced case list (https://docs.cbioportal.org/
file-formats/). Days count from each file's diagnosis event, which is cBioPortal's day 0; a
relative file without one counts from its own day 0. A local file is refused (the kit does not
de-identify), and so is a calendar-dated file with no diagnosis event to count days from.
``NOTES``, one of the files returned, lists the licenses the files carry, what is refused, the
ids that were not the study's own and what is not written (documents, omics, undated entries).
Columns cBioPortal does not define (NAME, NOTE, DRUGS, INTENT, LINE, STOPPED_FOR, UNIT, LOW,
HIGH, TYPE) carry the kit's own fields, so ``cbioportal.read_study`` reads the study back to the
same entries. docs/cbioportal.md.
"""

from __future__ import annotations

import re
from datetime import date

from tumorkit.model import DAYS_PER_MONTH, PLANNED, PatientFile, by_date, is_date

NOTES = "export_notes.txt"
_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")
PATIENT_COLUMNS = (  # (column, display name, description, datatype)
    ("PATIENT_ID", "Patient Identifier", "Patient identifier", "STRING"),
    ("SEX", "Sex", "Sex as recorded", "STRING"),
    ("AGE", "Age at Diagnosis", "Age at diagnosis in years", "NUMBER"),
    ("STAGE", "Stage", "Stage as recorded", "STRING"),
    ("CANCER_TYPE_DETAILED", "Cancer Type Detailed", "The diagnosis as recorded", "STRING"),
    ("OS_STATUS", "Overall Survival Status", "Overall survival status", "STRING"),
    ("OS_MONTHS", "Overall Survival (Months)", "Overall survival in months since diagnosis",
     "NUMBER"))
SAMPLE_COLUMNS = (("PATIENT_ID", "Patient Identifier", "Patient identifier", "STRING"),
                  ("SAMPLE_ID", "Sample Identifier", "Sample identifier", "STRING"))
TIMELINE = {  # kind -> (file suffix, EVENT_TYPE, columns after the four cBioPortal needs)
    "treatment": ("treatment", "TREATMENT",
                  ("NAME", "AGENT", "DRUGS", "INTENT", "LINE", "STOPPED_FOR", "NOTE")),
    "lab": ("lab_test", "LAB_TEST", ("NAME", "TEST", "RESULT", "UNIT", "LOW", "HIGH")),
    "imaging": ("imaging", "IMAGING", ("NAME", "DIAGNOSTIC_TYPE", "DIAGNOSTIC_TYPE_DETAILED",
                                       "RESULT")),
    "procedure": ("surgery", "SURGERY", ("NAME", "NOTE")),
    "event": ("status", "STATUS", ("NAME", "STATUS", "TYPE", "NOTE")),
    "sequencing": ("sequencing", "SEQUENCING", ("SAMPLE_ID", "SPECIMEN_SITE", "SPECIMEN_TYPE")),
}
MAF_COLUMNS = ("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "HGVSp_Short",
               "t_ref_count", "t_alt_count", "t_depth")
# Sequence Ontology consequences with exactly one MAF class; any other is written as given
MAF_CLASS = {"missense_variant": "Missense_Mutation", "stop_gained": "Nonsense_Mutation",
             "inframe_deletion": "In_Frame_Del", "inframe_insertion": "In_Frame_Ins",
             "splice_acceptor_variant": "Splice_Site", "splice_donor_variant": "Splice_Site",
             "start_lost": "Translation_Start_Site", "stop_lost": "Nonstop_Mutation"}


def _cell(value) -> str:
    """A value as one TSV cell: tabs and line breaks become spaces; None is empty."""
    if value is None or isinstance(value, bool):
        return ""
    return " ".join(str(value).replace("\t", " ").splitlines()).strip()


def _tsv(rows) -> bytes:
    return ("\n".join("\t".join(_cell(c) for c in r) for r in rows) + "\n").encode()


def _clinical(columns, rows) -> bytes:
    """A clinical file: the four ``#`` header rows, the column names, then the rows."""
    head = [["#" + c[i] if j == 0 else c[i] for j, c in enumerate(columns)] for i in (1, 2, 3)]
    head.append(["#1"] + ["1"] * (len(columns) - 1))
    return _tsv(head + [[c[0] for c in columns]] + [[r.get(c[0], "NA") or "NA" for c in columns]
                                                    for r in rows])


def _meta(*pairs) -> bytes:
    """``key: value`` lines; a value keeps its tabs (a case list's ids) but not line breaks."""
    return "".join(f"{k}: {' '.join(str(v).splitlines()).strip()}\n" for k, v in pairs).encode()


def _origin(f: PatientFile) -> str | None:
    """Day 0: the earliest diagnosis event, else a relative file's anchor, else None."""
    found = [e.date for e in f.active if e.kind == "event" and is_date(e.date)
             and isinstance(e.details, dict) and e.details.get("type") == "diagnosis"]
    return min(found) if found else (f.anchor if f.dates == "relative" else None)


def _text(value) -> str:
    return value if isinstance(value, str) else ""


def _number(value):
    return value if isinstance(value, (int, float)) and not isinstance(value, bool) else None


def write(files, *, study_id, name, description) -> dict[str, bytes]:
    """The study's files, by path, for ``files`` (patient files). ``NOTES`` is among them
    whenever there is anything to say: the licenses, the files refused, the ids replaced and
    what is not written, with the reasons."""
    refused, skipped, renamed = [], [], []
    written: dict = {}   # (study, study_patient_id) -> the file written for that patient
    licenses: dict = {}  # license text ("" = none recorded) -> the file ids that carry it
    if not isinstance(study_id, str) or not _ID.fullmatch(study_id):
        return {NOTES: (f"Refused: the study id {str(study_id)[:40]!r} is not letters, digits, "
                        "dot, dash and underscore (at most 64)\n").encode()}
    title = _cell(name) or study_id
    common = ("cancer_study_identifier", study_id)
    patients, samples, maf, timeline, ids, cancers = [], [], [], {}, set(), set()
    for i, f in enumerate(files if isinstance(files, (list, tuple)) else []):
        if not isinstance(f, PatientFile):
            refused.append(f"item {i + 1}: not a patient file")
            continue
        if f.kind == "local":
            refused.append(f"{f.id}: a local file; the kit does not de-identify, so only public "
                           "and synthetic files are exported")
            continue
        origin = _origin(f)
        if origin is None:
            refused.append(f"{f.id}: calendar dates and no diagnosis event to count days from")
            continue
        p = f.profile
        own, of = _text(p.get("study_patient_id")), _text(p.get("study"))
        # the same patient twice only within a study that has an id: without one, two files
        # with the same study_patient_id may be two studies' patients
        if own and of and (of, own) in written:
            refused.append(f"{f.id}: the same patient as {written[(of, own)]} ({own[:40]} of "
                           f"{of[:40]}): left out")
            continue
        why = ("no study_patient_id (a file the kit made)" if not own else
               f"its study_patient_id {own[:40]!r} is not a plain id" if not _ID.fullmatch(own)
               else f"its study_patient_id {own} is taken by another patient or sample id"
               if own in ids else "")
        pid = f.id if why else own
        if pid in ids:
            refused.append(f"{f.id}: its patient id {pid} is taken by another file")
            continue
        if why:
            renamed.append(f"{f.id}: written as PATIENT_ID {pid}: {why}")
        if own and of:
            written[(of, own)] = f.id
        ids.add(pid)
        cancers.add(f.cancer)
        licenses.setdefault(_text(p.get("license")).strip(), []).append(f.id)

        def days(d, origin=origin):
            return (date.fromisoformat(d) - date.fromisoformat(origin)).days

        row = {"PATIENT_ID": pid, "SEX": _text(p.get("sex")), "STAGE": _text(p.get("stage")),
               "CANCER_TYPE_DETAILED": _text(p.get("diagnosis"))}
        if _number(p.get("age_at_diagnosis")) is not None:
            row["AGE"] = str(p["age_at_diagnosis"])
        events = [e for e in by_date(f.active) if e.kind == "event"
                  and isinstance(e.details, dict)]
        deaths = [e for e in events if e.details.get("type") == "death"]
        death = next((e for e in deaths if is_date(e.date)), None)
        last = [e for e in events if e.details.get("type") == "last contact" and is_date(e.date)]
        if deaths:  # a death without a date is still a death: deceased, with no OS_MONTHS
            row["OS_STATUS"] = "1:DECEASED"
            if death is not None:
                row["OS_MONTHS"] = f"{days(death.date) / DAYS_PER_MONTH:.2f}"
        elif last:
            row["OS_STATUS"] = "0:LIVING"
            row["OS_MONTHS"] = f"{days(last[-1].date) / DAYS_PER_MONTH:.2f}"
        elif p.get("vital_status") in ("deceased", "living"):
            row["OS_STATUS"] = "1:DECEASED" if p["vital_status"] == "deceased" else "0:LIVING"
        patients.append(row)

        left = {}
        for e in by_date(f.active):
            d = e.details if isinstance(e.details, dict) else {}
            if e.kind not in TIMELINE:
                left[e.kind] = left.get(e.kind, 0) + 1
                continue
            if e.status == PLANNED or (e.kind != "sequencing" and not is_date(e.date)):
                left[f"{e.kind} (planned or undated)"] = left.get(
                    f"{e.kind} (planned or undated)", 0) + 1
                continue
            start = days(e.date) if is_date(e.date) else None
            out = {"PATIENT_ID": pid, "START_DATE": start, "EVENT_TYPE": TIMELINE[e.kind][1],
                   "STOP_DATE": days(e.end_date) if is_date(e.end_date) else None,
                   "NAME": e.name}
            if e.kind == "sequencing":
                variants = [v for v in d.get("variants", []) if isinstance(v, dict)]
                if not variants:
                    left["sequencing (no variant)"] = left.get("sequencing (no variant)", 0) + 1
                    continue
                own = _text(d.get("sample"))
                sid = own if _ID.fullmatch(own) and own not in ids else f"{pid}-S{len(samples) + 1}"
                if not own:
                    renamed.append(f"{f.id}: a sample written as {sid}: no sample name")
                elif sid != own:
                    renamed.append(f"{f.id}: sample {own[:40]!r} written as {sid}: " + (
                        "not a plain id" if not _ID.fullmatch(own)
                        else "taken by another patient or sample id"))
                ids.add(sid)
                samples.append({"PATIENT_ID": pid, "SAMPLE_ID": sid})
                for v in variants:
                    alt, depth = _number(v.get("alt")), _number(v.get("depth"))
                    cls = _text(v.get("consequence"))
                    maf.append((v.get("gene"), MAF_CLASS.get(cls.split("&")[0], cls), sid,
                                v.get("change"),
                                depth - alt if alt is not None and depth is not None else None,
                                alt, depth))
                if start is None:
                    continue
                out = {**out, "SAMPLE_ID": sid, "SPECIMEN_SITE": _text(d.get("site")),
                       "SPECIMEN_TYPE": _text(d.get("sample_type"))}
            elif e.kind == "treatment":
                drugs = d.get("drugs") if isinstance(d.get("drugs"), list) else []
                out |= {"AGENT": e.name, "DRUGS": ";".join(x for x in drugs if isinstance(x, str)),
                        "INTENT": _text(d.get("intent")), "LINE": _number(d.get("line")),
                        "STOPPED_FOR": _text(d.get("stopped_for")), "NOTE": _text(d.get("note"))}
            elif e.kind == "lab":
                own_range = d.get("ref_source") == "the lab report"
                out |= {"TEST": _text(d.get("analyte")) or e.name,
                        "RESULT": _number(d.get("value")), "UNIT": _text(d.get("unit")),
                        "LOW": _number(d.get("low")) if own_range else None,
                        "HIGH": _number(d.get("high")) if own_range else None}
            elif e.kind == "imaging":
                out |= {"DIAGNOSTIC_TYPE": _text(d.get("modality")),
                        "DIAGNOSTIC_TYPE_DETAILED": _text(d.get("description")),
                        "RESULT": e.result}
            elif e.kind == "event":
                out |= {"STATUS": e.name, "TYPE": _text(d.get("type")),
                        "NOTE": _text(d.get("note"))}
            else:
                out |= {"NOTE": _text(d.get("note"))}
            timeline.setdefault(e.kind, []).append(out)
        if left:
            skipped.append(f"{f.id}: " + ", ".join(f"{k} {n}" for k, n in left.items()))

    about = (_cell(description) or title).rstrip(".")
    if len(licenses) == 1 and "" not in licenses:  # every file carries the same terms
        about += f". License: {next(iter(licenses))}"
    elif licenses:
        about += (f". Several licenses apply, or some files record none: see {NOTES}"
                  if len(licenses) > 1 else f". No license is recorded in these files: see {NOTES}")
    out = {"meta_study.txt": _meta(
        ("type_of_cancer", cancers.pop() if len(cancers) == 1 else "mixed"), common,
        ("name", title), ("description", about), ("add_global_case_list", "true"))}
    for which, columns, rows in (("patient", PATIENT_COLUMNS, patients),
                                 ("sample", SAMPLE_COLUMNS, samples)):
        out[f"meta_clinical_{which}.txt"] = _meta(
            common, ("genetic_alteration_type", "CLINICAL"),
            ("datatype", f"{which.upper()}_ATTRIBUTES"),
            ("data_filename", f"data_clinical_{which}.txt"))
        out[f"data_clinical_{which}.txt"] = _clinical(columns, rows)
    for kind, rows in timeline.items():
        suffix, _, extra = TIMELINE[kind]
        columns = ("PATIENT_ID", "START_DATE", "STOP_DATE", "EVENT_TYPE", *extra)
        out[f"meta_timeline_{suffix}.txt"] = _meta(
            common, ("genetic_alteration_type", "CLINICAL"), ("datatype", "TIMELINE"),
            ("data_filename", f"data_timeline_{suffix}.txt"))
        out[f"data_timeline_{suffix}.txt"] = _tsv([columns] + [[r.get(c) for c in columns]
                                                               for r in rows])
    if maf:
        out["meta_mutations.txt"] = _meta(
            common, ("genetic_alteration_type", "MUTATION_EXTENDED"), ("datatype", "MAF"),
            ("stable_id", "mutations"), ("show_profile_in_analysis_tab", "true"),
            ("profile_name", "Mutations"),
            ("profile_description", "Protein-altering variants from the kit's sequencing entries"),
            ("data_filename", "data_mutations.txt"))
        out["data_mutations.txt"] = _tsv([MAF_COLUMNS] + maf)
        out["case_lists/cases_sequenced.txt"] = _meta(
            common, ("stable_id", f"{study_id}_sequenced"), ("case_list_name", "Sequenced"),
            ("case_list_description", "Samples with mutation data"),
            ("case_list_ids", "\t".join(s["SAMPLE_ID"] for s in samples)))
    lines = []
    if licenses:  # the terms travel with the files: some studies forbid passing them on
        lines.append("Licenses (the terms each file was imported under; check them before "
                     "passing these files on):")
        lines += [f"  {' '.join(text.splitlines()) if text else '(none recorded)'}: "
                  f"{', '.join(ids_)}" for text, ids_ in licenses.items()]
    lines += [f"Refused: {r}" for r in refused] + [f"Id not the study's own: {r}"
                                                   for r in renamed]
    lines += [f"Not written: {s}" for s in skipped]
    if lines:
        out[NOTES] = ("\n".join(lines) + "\n").encode()
    return out
