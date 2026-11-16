"""The patient file: what every intake route writes and every workbench reads.

A file is immutable. ``add_version`` returns a new file with the entries appended and one more
version. Nothing is ever deleted: a wrong entry is withdrawn by a later version. Findings and
alerts are not stored here. Each workbench computes them from a file (``tumorkit.workbench``), so
the report at an old version is the workbenches run on ``file.at(n)``.

The science rules the types carry (docs/architecture.md):

* every ``Finding`` and ``Alert`` says whether it is observed, a model inference or a hypothesis;
* every threshold is a ``Source``: a guideline, the literature, a calibration or a placeholder;
* a file says whether its data is synthetic, public or local.

What ``Entry.details`` holds for each kind is the contract between routes and workbenches::

    lab          analyte, value, unit, low, high, ref_source, ref_cite, known, reported
    sequencing   sample, assay, panel, variants [{gene, change, consequence, vaf, alt, depth}],
                 rejected
    document,    doc_type, text, facts [{name, value, sentence}], pages, attachment,
    pathology    queued_reason
    imaging      modality, body_part, description, text, read {status, new_sites, set_aside},
                 header, attachment, lesions [{id, site, role, node, mm, state}]
                 (a lesion keeps its id from scan to scan; role is one of LESION_ROLES; mm is
                 its longest diameter, or the short axis when node is true)
    treatment    intent, note, drugs [name], line, stopped_for
                 (name = drug or regimen, date = start, end_date = stop; line is the line of
                 therapy when the record states it; stopped_for is one of STOP_REASONS)
    procedure    note
    event        note, type     (type, when given, is one of EVENT_TYPES)
    evidence     source, ref, url, statement, level, about {gene, change, cancer, drug}, fetched,
                 license      (reference material looked up for the file, not an event in the
                 patient's course: it has no date and the timeline's lanes leave it out)

The keys a workbench reads (a lab's value, a variant's gene and change, a fact's name, value and
sentence, an imaging read) are checked when a version is added and when a file is loaded.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field, replace
from datetime import date, datetime, timedelta, timezone

OBSERVED, INFERENCE, HYPOTHESIS = "observed", "model inference", "hypothesis"
EVIDENCE = (OBSERVED, INFERENCE, HYPOTHESIS)
IMPLEMENTED, VALIDATED, PLANNED, QUEUED = (
    "implemented", "experimentally validated", "planned", "queued")
ENTRY_STATUS = (IMPLEMENTED, PLANNED, QUEUED)
GUIDELINE, LITERATURE, CALIBRATION, PLACEHOLDER = (
    "guideline", "literature", "calibration", "placeholder")
SOURCE_KINDS = (GUIDELINE, LITERATURE, CALIBRATION, PLACEHOLDER)
KINDS = ("lab", "sequencing", "pathology", "imaging", "document", "treatment", "procedure",
         "event", "record", "evidence")
REFERENCE_KINDS = ("evidence",)  # looked up for the file, not part of the patient's course
LESION_ROLES = ("target", "non-target", "new")
EVENT_TYPES = ("diagnosis", "progression", "recurrence", "death", "last contact")
STOP_REASONS = ("progression", "toxicity", "completed", "other")
FILE_KINDS = ("synthetic", "public", "local")
DATES = ("calendar", "relative")
RELATIVE_ANCHOR = "2000-01-01"  # plainly not real: relative files count days from it
DAYS_PER_MONTH = 30.4375
# ponytail: fixed placeholder weights, not a validated score; a triage model calibrated on
# outcomes would replace them
TRUST = {"strong": 1.0, "moderate": 0.6, "weak": 0.3}
DISCLAIMER = "Research and decision support for clinicians; not a diagnosis or a prescription."
SCHEMA = 1

_DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
_MISSING = object()


def is_date(text) -> bool:
    """True for an ISO calendar date such as ``2026-03-14``."""
    if not isinstance(text, str) or not _DATE.fullmatch(text):
        return False
    try:
        date.fromisoformat(text)
    except ValueError:
        return False
    return True


def jsonable(value, what: str):
    """``value`` as plain JSON types (tuples become lists), or ValueError naming ``what``."""
    try:
        return json.loads(json.dumps(value, allow_nan=False))
    except (TypeError, ValueError) as err:
        raise ValueError(f"{what}: holds something that cannot be saved as JSON ({err})") from None


def _evidence(label: str) -> None:
    if label not in EVIDENCE:
        raise ValueError(f"evidence: {label!r} is not one of {', '.join(EVIDENCE)}")


@dataclass(frozen=True)
class Source:
    """Where a threshold comes from. A placeholder must never look validated."""
    kind: str
    cite: str = ""

    def __post_init__(self):
        if self.kind not in SOURCE_KINDS:
            raise ValueError(f"source: {self.kind!r} is not one of {', '.join(SOURCE_KINDS)}")


@dataclass(frozen=True)
class Entry:
    """One dated thing in a file: a test result, a treatment line, a procedure or an event."""
    kind: str
    name: str
    result: str = ""
    date: str | None = None      # ISO date; relative files count from RELATIVE_ANCHOR
    end_date: str | None = None  # treatments
    workbench: str = ""          # key of the workbench that opens it
    status: str = IMPLEMENTED    # implemented, planned or queued
    details: dict = field(default_factory=dict)
    source: str = ""             # the route and the file's name, or "typed"
    id: str = ""                 # assigned by add_version


@dataclass(frozen=True)
class Version:
    n: int
    created: str                 # ISO datetime
    event: str                   # what arrived, or why something was withdrawn
    author: str = ""
    entry_ids: tuple = ()        # added in this version
    withdrawn: tuple = ()        # withdrawn in this version
    profile: dict = field(default_factory=dict)  # fields set in this version; None removes one


@dataclass(frozen=True)
class Finding:
    key: str                     # stable across versions, so two reports can be compared
    text: str
    evidence: str
    workbench: str = ""
    entry_ids: tuple = ()
    detail: dict = field(default_factory=dict)  # may hold value, unit, uncertainty

    def __post_init__(self):
        _evidence(self.evidence)


@dataclass(frozen=True)
class Alert:
    what: str
    evidence: str
    rule: str                    # how it was decided
    threshold: Source | None = None  # None: an observed fact with no threshold
    date: str | None = None
    trust: str = "strong"
    why_trust: str = ""
    consequence: int = 2         # 3 changes the picture of the disease, 2 may change care, 1 a look
    opens: tuple = ("", "")      # (workbench key, entry id)
    key: str = ""                # stable across versions, like Finding.key, so two reports can
    #                              tell "still raised" from "cleared and raised again"

    def __post_init__(self):
        _evidence(self.evidence)
        if self.trust not in TRUST:
            raise ValueError(f"trust: {self.trust!r} is not one of {', '.join(TRUST)}")
        if self.consequence not in (1, 2, 3):
            raise ValueError("consequence: 1, 2 or 3")
        if self.threshold is not None and not isinstance(self.threshold, Source):
            raise ValueError("threshold: a Source, or None for an observed fact with no threshold")

    @property
    def priority(self) -> float:
        return self.consequence * TRUST[self.trust]


@dataclass(frozen=True)
class PatientFile:
    id: str                      # a local code such as P-0001, never a real identifier
    title: str
    cancer: str
    kind: str = "local"          # synthetic, public or local
    dates: str = "calendar"      # calendar, or relative (shown as "day 120")
    anchor: str | None = None    # the date offsets are counted from
    entries: tuple = ()
    versions: tuple = ()
    schema: int = SCHEMA

    @property
    def profile(self) -> dict:
        out: dict = {}
        for v in self.versions:
            for key, value in v.profile.items():
                if value is None:
                    out.pop(key, None)
                else:
                    out[key] = value
        return out

    @property
    def active(self) -> tuple:
        """The entries not withdrawn."""
        gone = {i for v in self.versions for i in v.withdrawn}
        return tuple(e for e in self.entries if e.id not in gone)

    @property
    def latest(self) -> Version:
        return self.versions[-1]

    def at(self, n: int) -> PatientFile:
        """The file as it was at version ``n``."""
        if not 1 <= n <= len(self.versions):
            raise ValueError(f"this file has versions 1 to {len(self.versions)}, not {n}")
        versions = self.versions[:n]
        keep = {i for v in versions for i in v.entry_ids}
        return replace(self, versions=versions,
                       entries=tuple(e for e in self.entries if e.id in keep))

    def entry(self, entry_id: str) -> Entry | None:
        return next((e for e in self.entries if e.id == entry_id), None)

    def version_of(self, entry_id: str) -> int | None:
        """The version that added an entry."""
        return next((v.n for v in self.versions if entry_id in v.entry_ids), None)

    def to_dict(self) -> dict:
        return {
            "schema": self.schema, "id": self.id, "title": self.title, "cancer": self.cancer,
            "kind": self.kind, "dates": self.dates, "anchor": self.anchor,
            "entries": [{"id": e.id, "kind": e.kind, "name": e.name, "result": e.result,
                         "date": e.date, "end_date": e.end_date, "workbench": e.workbench,
                         "status": e.status, "source": e.source, "details": e.details}
                        for e in self.entries],
            "versions": [{"n": v.n, "created": v.created, "event": v.event, "author": v.author,
                          "entry_ids": list(v.entry_ids), "withdrawn": list(v.withdrawn),
                          "profile": v.profile} for v in self.versions]}

    @staticmethod
    def from_dict(d) -> PatientFile:
        """A file from its JSON form. The JSON may have been edited by hand or written by a newer
        kit, so every field is checked and a ValueError names the one that is wrong."""
        if not isinstance(d, dict):
            raise ValueError("file: not a patient file (expected a JSON object)")
        if d.get("schema") != SCHEMA:
            raise ValueError(f"schema: this kit reads schema {SCHEMA}, the file says "
                             f"{d.get('schema')!r}")
        entries = []
        for i, e in enumerate(_get(d, "entries", list)):
            where = f"entries[{i}]."
            if not isinstance(e, dict):
                raise ValueError(f"entries[{i}]: not an object")
            entry = Entry(
                id=_get(e, "id", str, where), kind=_get(e, "kind", str, where),
                name=_get(e, "name", str, where), result=_get(e, "result", str, where, ""),
                date=_get(e, "date", (str, type(None)), where, None),
                end_date=_get(e, "end_date", (str, type(None)), where, None),
                workbench=_get(e, "workbench", str, where, ""),
                status=_get(e, "status", str, where, IMPLEMENTED),
                source=_get(e, "source", str, where, ""),
                details=_get(e, "details", dict, where, {}))
            if not entry.id:
                raise ValueError(f"{where}id: missing")
            try:
                _check_entry(entry)
            except ValueError as err:
                raise ValueError(f"{where}{err}") from None
            entries.append(entry)
        ids = [e.id for e in entries]
        if len(set(ids)) != len(ids):
            raise ValueError("entries: two entries share an id")
        versions, added, gone = [], {}, set()  # added: entry id -> the version that added it
        for i, v in enumerate(_get(d, "versions", list)):
            where = f"versions[{i}]."
            if not isinstance(v, dict):
                raise ValueError(f"versions[{i}]: not an object")
            version = Version(
                n=_get(v, "n", int, where), created=_get(v, "created", str, where),
                event=_get(v, "event", str, where, ""), author=_get(v, "author", str, where, ""),
                entry_ids=tuple(_get(v, "entry_ids", list, where, [])),
                withdrawn=tuple(_get(v, "withdrawn", list, where, [])),
                profile=_get(v, "profile", dict, where, {}))
            if version.n != i + 1:
                raise ValueError(f"{where}n: versions are numbered 1, 2, 3 in order")
            try:
                datetime.fromisoformat(version.created)
            except ValueError:
                raise ValueError(f"{where}created: {version.created[:40]!r} is not an ISO date "
                                 "and time") from None
            for x in version.entry_ids + version.withdrawn:
                if x not in ids:
                    raise ValueError(f"versions: version {version.n} names entry {x!r}, which "
                                     "is not in the file")
            for x in version.withdrawn:
                if x not in added:
                    raise ValueError(f"versions: version {version.n} withdraws {x!r}, which is "
                                     "not added yet")
                if x in gone:
                    raise ValueError(f"versions: version {version.n} withdraws {x!r}, which is "
                                     "already withdrawn")
                gone.add(x)
            for x in version.entry_ids:
                if x in added:
                    raise ValueError(f"versions: version {version.n} adds {x!r}, which version "
                                     f"{added[x]} added")
                added[x] = version.n
            versions.append(version)
        if not versions:
            raise ValueError("versions: a file has at least version 1")
        orphans = [i for i in ids if i not in added]
        if orphans:
            raise ValueError(f"entries: {orphans[0]} is not added by any version")
        f = PatientFile(
            id=_get(d, "id", str), title=_get(d, "title", str),
            cancer=_get(d, "cancer", str).strip().lower(),  # as new_file writes it
            kind=_get(d, "kind", str), dates=_get(d, "dates", str),
            anchor=_get(d, "anchor", (str, type(None)), "", None),
            entries=tuple(entries), versions=tuple(versions))
        _check_file(f)
        return f


def _get(obj: dict, key: str, kinds, where: str = "", default=_MISSING):
    if key not in obj:
        if default is _MISSING:
            raise ValueError(f"{where}{key}: missing")
        return default
    value = obj[key]
    if not isinstance(value, kinds) or isinstance(value, bool):
        raise ValueError(f"{where}{key}: wrong type ({type(value).__name__})")
    return value


def _check_file(f: PatientFile) -> None:
    if not f.id.strip():
        raise ValueError("id: a file needs an id")
    if not f.title.strip():
        raise ValueError("title: a file needs a title")
    if not f.cancer.strip():
        raise ValueError("cancer: a file needs the name of its cancer")
    if f.kind not in FILE_KINDS:
        raise ValueError(f"kind: {f.kind!r} is not one of {', '.join(FILE_KINDS)}")
    if f.dates not in DATES:
        raise ValueError(f"dates: {f.dates!r} is not one of {', '.join(DATES)}")
    if f.anchor is not None and not is_date(f.anchor):
        raise ValueError(f"anchor: {f.anchor!r} is not a date like 2026-03-14")
    if f.dates == "relative" and f.anchor is None:
        raise ValueError("anchor: a relative file needs one")


def _check_entry(e) -> None:
    if not isinstance(e, Entry):
        raise ValueError("entries: each one is an Entry")
    if e.kind not in KINDS:
        raise ValueError(f"kind: {e.kind!r} is not one of {', '.join(KINDS)}")
    if not isinstance(e.name, str) or not e.name.strip():
        raise ValueError("name: an entry needs a name")
    for label, value in (("date", e.date), ("end_date", e.end_date)):
        if value is not None and not is_date(value):
            raise ValueError(f"{label}: {value!r} is not a date like 2026-03-14")
    if e.date and e.end_date and e.end_date < e.date:
        raise ValueError("end_date: it ends before it starts")
    if e.status not in ENTRY_STATUS:
        raise ValueError(f"status: {e.status!r} is not one of {', '.join(ENTRY_STATUS)}")
    if not isinstance(e.details, dict):
        raise ValueError("details: must be a dict")
    _check_details(e.kind, e.details)


def _finite(value) -> bool:
    """A finite int or float, not a bool."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:  # an int too large for a float
        return False


def _check_details(kind: str, d: dict) -> None:
    """The details keys the workbenches and engines read, by kind (the table at the top of this
    module). Optional keys are checked only when present, so an older file stays valid."""
    def need(ok: bool, key: str, what: str) -> None:
        if not ok:
            raise ValueError(f"details.{key}: {what}")

    lists = (list, tuple)  # a tuple becomes a list when the details are saved
    if kind == "lab":
        need(_finite(d.get("value")), "value", "a finite number is needed")
        for key in ("analyte", "unit"):
            need(isinstance(d.get(key), str), key, "text is needed")
        for key in ("low", "high"):
            need(d.get(key) is None or _finite(d[key]), key, "a finite number or null")
    elif kind == "sequencing":
        variants = d.get("variants")
        need(isinstance(variants, lists), "variants", "a list of variants is needed")
        for i, v in enumerate(variants):
            need(isinstance(v, dict), f"variants[{i}]", "an object is needed")
            for key in ("gene", "change"):
                need(isinstance(v.get(key), str), f"variants[{i}].{key}", "text is needed")
            vaf = v.get("vaf")
            need(vaf is None or (_finite(vaf) and 0 <= vaf <= 1), f"variants[{i}].vaf",
                 "a number from 0 to 1, or null")
    elif kind in ("document", "pathology"):
        facts = d.get("facts", [])
        need(isinstance(facts, lists), "facts", "a list of facts")
        for i, f in enumerate(facts):
            need(isinstance(f, dict), f"facts[{i}]", "an object is needed")
            for key in ("name", "value", "sentence"):
                need(isinstance(f.get(key), str), f"facts[{i}].{key}", "text is needed")
        need(isinstance(d.get("text", ""), str), "text", "text, when given")
    elif kind == "imaging":
        read = d.get("read")
        need(read is None or isinstance(read, dict), "read", "an object or null")
        if read is not None:
            need(read.get("status") is None or isinstance(read["status"], str), "read.status",
                 "text or null")
            for key in ("new_sites", "set_aside"):
                need(isinstance(read.get(key, []), lists), f"read.{key}", "a list")
        lesions = d.get("lesions", [])
        need(isinstance(lesions, lists), "lesions", "a list, when given")
        for i, les in enumerate(lesions):
            need(isinstance(les, dict), f"lesions[{i}]", "an object is needed")
            need(isinstance(les.get("id"), str) and les["id"].strip() != "", f"lesions[{i}].id",
                 "text is needed")
            need(les.get("role") in LESION_ROLES, f"lesions[{i}].role",
                 "one of " + ", ".join(LESION_ROLES))
            mm = les.get("mm")
            need(mm is None or (_finite(mm) and mm >= 0), f"lesions[{i}].mm",
                 "a number of 0 or more, or null")
            need(isinstance(les.get("node", False), bool), f"lesions[{i}].node", "true or false")
            for key in ("site", "state"):
                need(isinstance(les.get(key, ""), str), f"lesions[{i}].{key}", "text, when given")
    elif kind == "treatment":
        drugs = d.get("drugs", [])
        need(isinstance(drugs, lists) and all(isinstance(x, str) for x in drugs), "drugs",
             "a list of names, when given")
        line = d.get("line")
        need(line is None or (isinstance(line, int) and not isinstance(line, bool) and line >= 1),
             "line", "a whole number from 1, or null")
        need(d.get("stopped_for") is None or d["stopped_for"] in STOP_REASONS, "stopped_for",
             "one of " + ", ".join(STOP_REASONS) + ", or null")
    elif kind == "event":
        need(d.get("type") is None or d["type"] in EVENT_TYPES, "type",
             "one of " + ", ".join(EVENT_TYPES) + ", or null")
    elif kind == "evidence":
        for key in ("source", "ref", "statement"):
            need(isinstance(d.get(key), str) and d[key].strip() != "", key, "text is needed")
        for key in ("url", "level", "fetched", "license"):
            need(isinstance(d.get(key, ""), str), key, "text, when given")
        about = d.get("about", {})
        need(isinstance(about, dict), "about", "an object, when given")
        for key, value in about.items():
            need(isinstance(value, str), f"about.{key}", "text is needed")


def now() -> str:
    """The time now as an ISO datetime in UTC, to the second."""
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


_now = now  # its name before 0.2


def new_file(id: str, title: str, cancer: str, kind: str = "local", dates: str = "calendar",
             anchor: str | None = None, profile: dict | None = None, author: str = "",
             now: str | None = None) -> PatientFile:
    """A file with version 1 and no entries. ``now`` fixes the timestamp (tests)."""
    if dates == "relative":
        anchor = RELATIVE_ANCHOR
    first = Version(1, now or _now(), "File started", author, (), (),
                    jsonable(profile or {}, "profile"))
    f = PatientFile(id=id, title=title, cancer=cancer.strip().lower(), kind=kind, dates=dates,
                    anchor=anchor, versions=(first,))
    _check_file(f)
    return f


def add_version(file: PatientFile, entries=(), event: str = "", author: str = "", withdraw=(),
                profile: dict | None = None, now: str | None = None) -> PatientFile:
    """A new file with ``entries`` added (ids assigned), ``withdraw`` ids withdrawn and
    ``profile`` fields set, as one more version. Raises ValueError rather than add a bad entry."""
    entries, withdraw = list(entries), tuple(withdraw)
    patch = jsonable(profile or {}, "profile")
    if not (entries or withdraw or patch):
        raise ValueError("nothing to add: give entries, a withdrawal or profile fields")
    active = {e.id for e in file.active}
    if len(set(withdraw)) != len(withdraw):
        raise ValueError("withdraw: an entry is named twice")
    for i in withdraw:
        if i not in active:
            raise ValueError(f"cannot withdraw {i!r}: it is not an active entry of this file")
    last = max((int(e.id[1:]) for e in file.entries if re.fullmatch(r"e\d+", e.id)), default=0)
    new = []
    for k, e in enumerate(entries, start=1):
        _check_entry(e)
        new.append(replace(e, id=f"e{last + k:04d}", details=jsonable(e.details, "details")))
    if not event:
        parts = [f"{len(new)} added" if new else "",
                 f"{len(withdraw)} withdrawn" if withdraw else "",
                 "profile updated" if patch else ""]
        event = ", ".join(p for p in parts if p)
    version = Version(len(file.versions) + 1, now or _now(), event, author,
                      tuple(e.id for e in new), withdraw, patch)
    return replace(file, entries=file.entries + tuple(new), versions=file.versions + (version,))


def by_date(entries) -> list:
    """Entries in date order, undated last, same-day ones in the order they were added."""
    def order(e):
        number = int(e.id[1:]) if re.fullmatch(r"e\d+", e.id) else 0
        return (e.date is None, e.date or "", number, e.id)
    return sorted(entries, key=order)


def count(n: int, one: str, many: str) -> str:
    """``n`` with the word for one or for many: "1 study", "3 studies"."""
    return f"{n} {one if n == 1 else many}"


def day_of(file: PatientFile, d: str | None) -> int | None:
    """Days from the file's anchor to ``d``; None without an anchor or a date."""
    if d is None or file.anchor is None:
        return None
    return (date.fromisoformat(d) - date.fromisoformat(file.anchor)).days


def from_offset(file: PatientFile, days: float) -> str:
    """The ISO date ``days`` after the file's anchor."""
    if file.anchor is None:
        raise ValueError("this file has no anchor date to count days from")
    return (date.fromisoformat(file.anchor) + timedelta(days=round(days))).isoformat()


def show_date(file: PatientFile, d: str | None) -> str:
    """A date as the file shows it: a calendar date, "day 120" in a relative file."""
    if d is None:
        return "no date"
    return f"day {day_of(file, d)}" if file.dates == "relative" else d
