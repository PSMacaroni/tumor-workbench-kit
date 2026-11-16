"""The patient list as a worklist (docs/worklist.md): one row per file with what it holds, its
open alerts and its versions; sorts, filters, the list's state as address parameters, and what
changed in a file since the reader last opened it.

The list orders by what the record holds (open alerts by their consequence, the last change,
the stage a profile states, the id), never by a score that ranks patients. "Seen" is a value
the app keeps in the reader's session; nothing is written beside the files for it. An alert is
open until it carries a current review mark (any verdict) in the ``review.Ledger``.

Adapted from MuFFLe++ src/muffle/overview.py (the patient list half, MIT).
"""

from __future__ import annotations

import re

from tumorkit import cohort, overview, workbench
from tumorkit.model import FILE_KINDS, PatientFile, count

SORTS = ("Open alerts", "Last change", "Stage", "ID")
SORT_WORDS = dict(zip(SORTS, ("open", "change", "stage", "id"), strict=True))
# a stage as a profile states it: its leading Roman numeral (no staging table is shipped)
STAGE_RANK = {"0": 0, "I": 1, "II": 2, "III": 3, "IV": 4}
_STAGE = re.compile(r"\s*(?:stage\s+)?(0|IV|I{1,3})(?![IV])", re.IGNORECASE)
MAX_QUERY = cohort.MAX_QUERY
DEFAULTS = {"query": "", "stages": [], "genes": [], "holds": [], "kinds": [], "open_only": False,
            "sort": SORTS[0], "reverse": False}
# the address's names for the list's state; none is "view" or "patient", which the shell reads
ADDRESS = {"query": "q", "stages": "stage", "genes": "gene", "holds": "holds", "kinds": "kind",
           "open_only": "open", "sort": "sort", "reverse": "rev"}
_LISTS = ("stages", "genes", "holds", "kinds")
_FLAGS = ("open_only", "reverse")


def _genes(file: PatientFile) -> list[str]:
    """The genes of the variants the file's active sequencing entries record."""
    out = set()
    for e in file.active:
        variants = e.details.get("variants") if e.kind == "sequencing" else None
        for v in variants if isinstance(variants, list) else []:
            gene = v.get("gene") if isinstance(v, dict) else None
            if isinstance(gene, str) and gene.strip():
                out.add(gene.strip())
    return sorted(out)


def _holds(file: PatientFile) -> list[str]:
    """The registered workbenches that open one of the file's active entries, in their order."""
    active = file.active
    return [k for k, wb in workbench.load_all().items()
            if any(e.workbench == k or e.kind in wb.kinds for e in active)]


def row(file: PatientFile, ledger=None) -> dict:
    """One file's worklist row: ``cohort.row`` plus ``holds`` (workbench keys), ``genes``,
    ``alerts`` (each alert in queue order: key, what, consequence, evidence, open), ``open``
    (alerts without a current review mark), ``updated`` (the latest version's time) and
    ``latest_event``. ``alerts`` and ``open`` are None when a workbench cannot read the file
    (``problem`` says why)."""
    base = cohort.row(file)
    marks = ledger.current(file.id) if ledger is not None else {}
    alerts = None
    if base["problem"] is None:
        try:
            # ponytail: the queue runs a second time (cohort.row ran it); a ``queue`` argument
            # on cohort.row would halve a cold list
            alerts = [{"key": a.key or a.what, "what": a.what, "consequence": a.consequence,
                       "evidence": a.evidence, "open": not (a.key and a.key in marks)}
                      for a in overview.queue(file)]
        except Exception as err:  # noqa: BLE001  as cohort.row: one file stops no other row
            base["problem"] = f"a workbench cannot read it ({type(err).__name__}: {str(err)[:40]})"
    return {**base, "holds": _holds(file), "genes": _genes(file), "alerts": alerts,
            "open": None if alerts is None else sum(a["open"] for a in alerts),
            "updated": file.latest.created, "latest_event": file.latest.event}


def rows(files, ledger=None) -> list[dict]:
    """One ``row`` per file, in the order given."""
    return [row(f, ledger) for f in files]


def top_open(r: dict) -> dict | None:
    """The row's first open alert in queue order (highest priority first), or None."""
    return next((a for a in r["alerts"] or [] if a["open"]), None)


def stage_rank(stage) -> int | None:
    """0 to 4 for a stage that starts with 0, I, II, III or IV ("IIIA", "Stage II"); else None."""
    m = _STAGE.match(stage) if isinstance(stage, str) else None
    return STAGE_RANK[m.group(1).upper()] if m else None


def _natural(text: str) -> tuple:
    """"P-9" before "P-10": numbers compared as numbers."""
    return tuple((0, int(p), "") if p.isdigit() else (1, 0, p.lower())
                 for p in re.split(r"(\d+)", text) if p)


def _value(r: dict, by: str):
    if by == "Open alerts":
        if r["alerts"] is None:
            return None
        return (max((a["consequence"] for a in r["alerts"] if a["open"]), default=0), r["open"])
    if by == "Last change":
        return r["updated"] or None
    if by == "Stage":
        return stage_rank(r["stage"])
    return _natural(r["id"])


def sort_rows(rows, by: str = SORTS[0], reverse: bool = False) -> list[dict]:
    """The rows in the order ``by`` names (``SORTS``; another name sorts by the first), each in
    its natural direction, which ``reverse`` flips: the highest consequence among open alerts
    first (then the most open), the latest change first, the highest stage first, ids in order.
    A row without the value (a workbench cannot read it, no stage the list can read) stays last
    either way, and ties keep the order given."""
    by = by if by in SORTS else SORTS[0]
    have = [r for r in rows if _value(r, by) is not None]
    first = by != "ID"  # ids read up; every other column puts its largest first
    return (sorted(have, key=lambda r: _value(r, by), reverse=first != reverse)
            + [r for r in rows if _value(r, by) is None])


def matches(r: dict, query) -> bool:
    """Every word of ``query`` appears in the row's id, title, cancer, stage, diagnosis, genes
    or workbenches, case aside. A query that is not text, or longer than ``MAX_QUERY``, matches
    nothing; an empty one matches every row."""
    if not isinstance(query, str) or len(query) > MAX_QUERY:
        return False
    hay = " ".join([r["id"], r["title"], r["cancer"], r["stage"] or "", r["diagnosis"] or "",
                    *r["genes"], *r["holds"]]).casefold()
    return all(w in hay for w in query.casefold().split())


def filter_rows(rows, *, query="", stages=(), genes=(), holds=(), open_only=False,
                kinds=()) -> list[dict]:
    """The rows that match the search and every filter given: a stage among ``stages`` (a file
    with none is ``cohort.NOT_RECORDED``), any of ``genes``, every workbench in ``holds``, at
    least one open alert, a file kind among ``kinds``."""
    return [r for r in rows if matches(r, query)
            and (not stages or (r["stage"] or cohort.NOT_RECORDED) in stages)
            and (not genes or set(genes) & set(r["genes"]))
            and all(h in r["holds"] for h in holds)
            and (not open_only or bool(r["open"]))
            and (not kinds or r["kind"] in kinds)]


def to_address(state: dict) -> dict[str, str]:
    """The list's state as address parameters, only those not at their default: q=pik3ca,
    stage=II,III, gene=…, holds=labs,imaging, kind=synthetic, open=1, sort=stage, rev=1."""
    out = {}
    for k, name in ADDRESS.items():
        v = state.get(k, DEFAULTS[k])
        if v == DEFAULTS[k] or v in (None, "", [], ()):
            continue
        if k == "sort":
            out[name] = SORT_WORDS.get(v, "")
        elif k in _FLAGS:
            out[name] = "1"
        elif k in _LISTS:
            out[name] = ",".join(str(x) for x in v)
        else:
            out[name] = str(v).strip()
    return {k: v for k, v in out.items() if v}


def from_address(params, options: dict | None = None) -> dict:
    """``to_address``'s inverse: the list's state from an address (a link someone shared).
    Every value it does not know is dropped: a list value not among ``options[key]`` (the
    values the list offers for stages, genes, holds; kinds are ``FILE_KINDS``), a sort word it
    does not know, a query longer than ``MAX_QUERY``, anything that is not text."""
    options = options if isinstance(options, dict) else {}
    get = params.get if hasattr(params, "get") else (lambda _name: None)
    state = {k: (list(v) if isinstance(v, list) else v) for k, v in DEFAULTS.items()}
    for k, name in ADDRESS.items():
        raw = get(name)
        raw = raw.strip() if isinstance(raw, str) else ""
        if not raw:
            continue
        if k in _FLAGS:
            state[k] = raw.lower() in ("1", "true", "yes")
        elif k == "query":
            state[k] = raw if len(raw) <= MAX_QUERY else ""
        elif k == "sort":
            state[k] = next((s for s, w in SORT_WORDS.items() if w == raw.lower()), SORTS[0])
        else:
            allowed = FILE_KINDS if k == "kinds" else options.get(k)
            allowed = set(allowed) if isinstance(allowed, (list, tuple, set, frozenset)) else set()
            parts = [p.strip() for p in raw.split(",")]
            state[k] = list(dict.fromkeys(p for p in parts if p in allowed))
    return state


def seen(r: dict) -> dict:
    """What a row held when its file was opened: versions and the keys of its open alerts."""
    return {"versions": r["versions"],
            "open": sorted(a["key"] for a in r["alerts"] or [] if a["open"])}


def changed_since(r: dict, before) -> str:
    """What a file gained since it was last opened ("1 new version (Labs from CSV); 2 new open
    alerts"); "" when nothing was gained or it was not opened (``before`` None)."""
    if not isinstance(before, dict):
        return ""
    bits = []
    more = r["versions"] - before.get("versions", r["versions"])
    if more > 0:
        bits.append(f"{count(more, 'new version', 'new versions')} ({r['latest_event'][:40]})")
    new = {a["key"] for a in r["alerts"] or [] if a["open"]} - set(before.get("open", ()))
    if new:
        bits.append(count(len(new), "new open alert", "new open alerts"))
    return "; ".join(bits)
