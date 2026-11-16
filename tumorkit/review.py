"""Review marks: what a reader agreed or disagreed with, as a ledger beside the patient files.

A mark never changes a patient file. The marks of one file are ``reviews/<file id>.jsonl`` in the
store's folder, one JSON object per line, append only: a later mark on the same key replaces an
earlier one in ``current``, and a withdrawal is one more line, so nothing is erased. A mark is
tied to the finding's or alert's stable ``key``, so it survives new versions of the file; a mark
whose key is no longer produced is "stale" (the record or a rule changed since).

Nothing trains on the marks. A share disagreed is a count of readers' judgments, not a measured
error rate (docs/review.md).

ponytail: one writer at a time, like the store; an append is one short line and is not locked.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, fields, replace
from datetime import datetime
from pathlib import Path

from tumorkit import timeline
from tumorkit.model import PLACEHOLDER, Alert, Source, count, now
from tumorkit.store import FILE_ID

WHAT = ("finding", "alert")
VERDICTS = ("agree", "disagree", "unsure", "withdrawn")
TEXT_CHARS = 300   # the finding's words kept with a mark
KEY_CHARS = 300    # a longer key is refused (the kit's keys are tens of characters)
NOTE_CHARS = 2000  # a note longer than this is refused, so one line stays short
MIN_MARKS = 5
MIN_MARKS_SOURCE = Source(PLACEHOLDER, "under 5 marks a share disagreed is not shown; a round "
                                       "number, not derived from a power analysis")
TOO_FEW = "too few to read"
_FORMULA = ("=", "+", "-", "@", "\t", "\r")  # a spreadsheet runs a cell that starts with these


@dataclass(frozen=True, kw_only=True)
class Mark:
    """One reader's verdict on one finding or alert of one file, at one version."""
    file_id: str
    key: str          # a Finding.key or an Alert.key
    what: str         # "finding" or "alert"
    verdict: str      # agree, disagree, unsure or withdrawn
    note: str = ""
    by: str = ""
    at: str           # ISO datetime
    version: int      # the file version the mark was made on
    workbench: str = ""
    text: str = ""    # the finding's or alert's text at that time, cut to TEXT_CHARS


def _check(m: Mark) -> Mark:
    """``m`` with its text cut to TEXT_CHARS, or ValueError naming the field that is wrong."""
    if not isinstance(m.file_id, str) or not FILE_ID.fullmatch(m.file_id):
        raise ValueError(f"file_id: {str(m.file_id)[:40]!r} is not a file id (letters, digits, "
                         "dot, dash, underscore)")
    if not isinstance(m.key, str) or not m.key.strip():
        raise ValueError("key: the finding's or alert's key is needed")
    if len(m.key) > KEY_CHARS:
        raise ValueError(f"key: longer than {KEY_CHARS} characters")
    if m.what not in WHAT:
        raise ValueError(f"what: {str(m.what)[:40]!r} is not one of {', '.join(WHAT)}")
    if m.verdict not in VERDICTS:
        raise ValueError(f"verdict: {str(m.verdict)[:40]!r} is not one of {', '.join(VERDICTS)}")
    for name in ("note", "by", "workbench", "text"):
        if not isinstance(getattr(m, name), str):
            raise ValueError(f"{name}: text is needed")
    if len(m.note) > NOTE_CHARS:
        raise ValueError(f"note: longer than {NOTE_CHARS} characters")
    try:
        datetime.fromisoformat(m.at)
    except (TypeError, ValueError):
        raise ValueError(f"at: {str(m.at)[:40]!r} is not an ISO date and time") from None
    if isinstance(m.version, bool) or not isinstance(m.version, int) or m.version < 1:
        raise ValueError("version: a version number, 1 or more")
    return replace(m, text=m.text[:TEXT_CHARS])


_NAMES = tuple(f.name for f in fields(Mark))


class Ledger:
    """The review marks of one store folder: ``reviews/`` beside the patient files."""

    def __init__(self, root):
        self.folder = Path(root) / "reviews"

    def _path(self, file_id) -> Path:
        # a file id becomes a file name, so it is checked before it touches the disk
        if not isinstance(file_id, str) or not FILE_ID.fullmatch(file_id):
            raise ValueError(f"file_id: {str(file_id)[:40]!r} is not a file id")
        return self.folder / f"{file_id}.jsonl"

    def ids(self) -> list[str]:
        """Every file id with marks."""
        return sorted(p.stem for p in self.folder.glob("*.jsonl") if FILE_ID.fullmatch(p.stem))

    def add(self, mark: Mark) -> Mark:
        """Check ``mark`` and append it as one line; returns what was stored."""
        if not isinstance(mark, Mark):
            raise ValueError("mark: a review.Mark is needed")
        mark = _check(mark)
        path = self._path(mark.file_id)
        path.parent.mkdir(parents=True, exist_ok=True)
        line = json.dumps(asdict(mark), ensure_ascii=False) + "\n"
        if path.exists() and path.stat().st_size and not _ends_with_newline(path):
            line = "\n" + line  # a line cut short by a crash stays apart from this one
        with path.open("ab") as f:
            f.write(line.encode("utf-8"))
            f.flush()
        return mark

    def _read(self, file_id) -> tuple[list[Mark], int]:
        """The marks of a file in the order they were made, and how many lines were damaged."""
        path = self._path(file_id)
        if not path.exists():
            return [], 0
        out, damaged = [], 0
        for raw in path.read_bytes().split(b"\n"):
            if not raw.strip():
                continue
            try:
                d = json.loads(raw.decode("utf-8"))
                if not isinstance(d, dict):
                    raise ValueError("not an object")
                mark = _check(Mark(**{k: d[k] for k in _NAMES if k in d}))
                if mark.file_id != file_id:
                    raise ValueError("another file's mark")
            except (UnicodeDecodeError, ValueError, TypeError, RecursionError):
                # RecursionError: json.loads on a deeply nested line, such as "[" * 100_000
                damaged += 1
                continue
            out.append(mark)
        return out, damaged

    def marks(self, file_id) -> list[Mark]:
        """Every mark of a file, withdrawals included, oldest first. A damaged line is skipped
        (``problems`` counts it)."""
        return self._read(file_id)[0]

    def current(self, file_id) -> dict[str, Mark]:
        """Key to its latest mark; a key whose latest mark is a withdrawal has none."""
        latest = {m.key: m for m in self.marks(file_id)}
        return {k: m for k, m in latest.items() if m.verdict != "withdrawn"}

    def withdraw(self, file_id, key: str, by: str = "") -> Mark:
        """Append a withdrawal of the current mark on ``key``; the mark itself stays in the
        ledger."""
        latest = self.current(file_id).get(key) if isinstance(key, str) else None
        if latest is None:
            raise ValueError(f"key: {str(key)[:40]!r} has no mark to withdraw")
        return self.add(replace(latest, verdict="withdrawn", note="", by=by, at=now()))

    def problems(self) -> dict[str, str]:
        """File id to what was skipped, for every file with damaged lines."""
        out = {}
        for file_id in self.ids():
            n = self._read(file_id)[1]
            if n:
                out[file_id] = f"{count(n, 'damaged line', 'damaged lines')} skipped"
        return out


def _ends_with_newline(path: Path) -> bool:
    with path.open("rb") as f:
        f.seek(-1, 2)
        return f.read(1) == b"\n"


def about(item) -> tuple[str, str, str, str]:
    """What a mark records of a Finding or an Alert: (what, key, text, workbench). An alert's
    workbench is the one it opens ("" when ``opens`` is empty)."""
    if isinstance(item, Alert):
        return "alert", item.key, item.what, item.opens[0] if item.opens else ""
    return "finding", item.key, item.text, item.workbench


def status(file, ledger: Ledger) -> list[dict]:
    """Every current finding and alert of ``file`` with its latest mark (or None), then the
    marks whose key no longer comes out of any workbench (``stale``). A finding or an alert
    without a key cannot be marked and is left out, and so is a repeat of a (what, key) already
    listed."""
    current = ledger.current(file.id)
    rows, seen = [], set()
    for item in [*timeline.all_findings(file), *timeline.all_alerts(file)]:
        what, key, text, wb = about(item)
        if not key or (what, key) in seen:
            continue
        seen.add((what, key))
        rows.append({"what": what, "key": key, "text": text, "workbench": wb,
                     "evidence": item.evidence, "item": item, "mark": current.get(key),
                     "stale": False})
    produced = {r["key"] for r in rows}
    rows += [{"what": m.what, "key": k, "text": m.text, "workbench": m.workbench,
              "evidence": "", "item": None, "mark": m, "stale": True}
             for k, m in current.items() if k not in produced]
    return rows


def family(key: str) -> str:
    """A key's rule family: its first two parts ("labs:CA 15-3:rise:egtm" -> "labs:CA 15-3")."""
    return ":".join(key.split(":")[:2])


def summary(marks) -> list[dict]:
    """Per workbench and rule family, how many marks agree, disagree and are unsure, and the
    share disagreed (``TOO_FEW`` under MIN_MARKS). Only each key's latest mark counts, and a
    withdrawn one not at all. Highest share disagreed first."""
    latest = {(m.file_id, m.key): m for m in marks}
    groups: dict[tuple, dict] = {}
    for m in latest.values():
        if m.verdict == "withdrawn":
            continue
        g = groups.setdefault((m.workbench, family(m.key)), {
            "workbench": m.workbench, "family": family(m.key),
            "agree": 0, "disagree": 0, "unsure": 0})
        g[m.verdict] += 1
    out = []
    for g in groups.values():
        n = g["agree"] + g["disagree"] + g["unsure"]
        g["marks"] = n
        g["share_disagreed"] = round(g["disagree"] / n, 2) if n >= MIN_MARKS else TOO_FEW
        out.append(g)
    return sorted(out, key=lambda g: (g["share_disagreed"] == TOO_FEW,
                                      -g["disagree"] / g["marks"], g["workbench"], g["family"]))


def export_rows(marks) -> list[dict]:
    """One row per mark for a CSV, every field. A text cell that a spreadsheet would run as a
    formula gets a leading apostrophe."""
    def cell(v):
        return "'" + v if isinstance(v, str) and v.startswith(_FORMULA) else v
    return [{k: cell(v) for k, v in asdict(m).items()} for m in marks]
