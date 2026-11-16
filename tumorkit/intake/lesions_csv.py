"""Lesion measurements as a CSV: one row per lesion per scan. The rows of one date become one
imaging entry whose ``details.lesions`` holds them, for the response workbench.

Columns: ``date``, ``day`` or ``month``; ``lesion`` (its id, the same from scan to scan); ``role``
(target, non-target or new); optionally ``site``, ``node`` (yes or no: a node's size is its short
axis), ``mm`` (longest diameter, or short axis for a node), ``state`` and ``modality``. A state is
one of ``response.STATES`` that its role takes (``response.ROLE_STATES``), in any case; with no
state a target with a size is "measured" and any other lesion "present". Comma, semicolon or tab
separated; a decimal comma is read only with a semicolon or a tab. Lines starting with ``#``
before the header are skipped.
"""

from __future__ import annotations

import csv
import io
import math
import os

from tumorkit.intake import (
    Adapter,
    Rejected,
    Result,
    check_size,
    decode,
    refused,
    register,
    resolve_when,
)
from tumorkit.intake.labs_csv import _header, _number
from tumorkit.model import Entry

KEY = "lesions_csv"
COLUMNS = {"date": "date", "day": "day", "month": "month", "lesion": "lesion",
           "lesion id": "lesion", "id": "lesion", "site": "site", "organ": "site",
           "role": "role", "node": "node", "mm": "mm", "size mm": "mm", "size": "mm",
           "diameter mm": "mm", "state": "state", "status": "state", "modality": "modality"}
ROLES = {"target": "target", "non-target": "non-target", "non target": "non-target",
         "nontarget": "non-target", "new": "new"}
YES, NO = ("yes", "y", "true", "1"), ("no", "n", "false", "0", "")
EXAMPLE = b"""# Synthetic example, written by hand; not a real patient's measurements.
date,lesion,site,role,node,mm,state,modality
2026-01-05,T1,liver,target,no,42,measured,CT
2026-01-05,T2,lung,target,no,30,measured,CT
2026-01-05,T3,mediastinal node,target,yes,28,measured,CT
2026-01-05,N1,bone,non-target,no,,present,CT
2026-03-02,T1,liver,target,no,27,measured,CT
2026-03-02,T2,lung,target,no,20,measured,CT
2026-03-02,T3,mediastinal node,target,yes,18,measured,CT
2026-03-02,N1,bone,non-target,no,,present,CT
2026-04-27,T1,liver,target,no,25,measured,CT
2026-04-27,T2,lung,target,no,18,measured,CT
2026-04-27,T3,mediastinal node,target,yes,17,measured,CT
2026-04-27,N1,bone,non-target,no,,present,CT
2026-06-22,T1,liver,target,no,31,measured,CT
2026-06-22,T2,lung,target,no,24,measured,CT
2026-06-22,T3,mediastinal node,target,yes,20,measured,CT
2026-06-22,N1,bone,non-target,no,,present,CT
"""


def _norm(text: str) -> str:
    return " ".join(text.lower().replace("_", " ").replace("(", " ").replace(")", " ").split())


def read(data, *, filename="", file=None, **options) -> Result:
    """One imaging entry per date with its lesions; refused rows say their row (the header is
    row 1) and why."""
    from tumorkit.workbench.response import ROLE_STATES  # the states are the engine's

    try:
        check_size(data)
    except ValueError as err:
        return refused(filename, str(err))
    text, sep = _header(decode(data))
    try:
        rows = list(csv.reader(io.StringIO(text), delimiter=sep))
    except csv.Error as err:
        return refused(filename, f"not a readable CSV ({err})")
    head = rows[0] if rows else []
    cols = [COLUMNS.get(_norm(h)) for h in head]
    need = [c for c in ("lesion", "role") if c not in cols]
    if not {"date", "day", "month"} & set(cols):
        need.insert(0, "date, day or month")
    if need:
        return refused(filename, f"missing column(s): {', '.join(need)}. Expected: date (or day "
                                 "or month), lesion, role, and optionally site, node, mm, state, "
                                 "modality")
    out = Result()
    unknown = [h.strip()[:40] for h, c in zip(head, cols, strict=True) if h.strip() and not c]
    if unknown:
        out.notes.append(f"columns not read: {', '.join(unknown)}")
    groups: dict = {}  # date -> {"lesions": [...], "rows": {lesion id: row}, "modalities": [...]}
    seen_row = False
    for n, raw in enumerate(rows[1:], start=2):
        r = {c: v.strip() for c, v in zip(cols, raw, strict=False) if c}  # short rows are fine
        if not any(r.values()):
            continue
        seen_row = True
        reason = _row(r, n, sep, file, groups, ROLE_STATES)
        if reason:
            out.rejected.append(Rejected(f"row {n}", reason))
    if not seen_row:
        return refused(filename, "the CSV has a header but no rows")
    source = f"{KEY}: {os.path.basename(filename)}" if filename else KEY
    for when in sorted(groups):
        g = groups[when]
        mods = ", ".join(g["modalities"])
        counts = {role: sum(x["role"] == role for x in g["lesions"])
                  for role in ("target", "non-target", "new")}
        out.entries.append(Entry(
            kind="imaging", name="Lesion measurements" + (f" ({mods})" if mods else ""),
            result=", ".join(f"{k} {v}" for k, v in counts.items() if v), date=when,
            workbench="response", source=source,
            details={"modality": mods or None, "lesions": g["lesions"]}))
    return out


def _row(r: dict, n: int, sep: str, file, groups: dict, role_states: dict) -> str | None:
    """Adds the row's lesion to its date's group, or returns why the row is refused."""
    lesion = " ".join(r.get("lesion", "").split())
    if not lesion:
        return "no lesion id"
    role = ROLES.get(_norm(r.get("role", "")))
    if role is None:
        return f"role {r.get('role', '')[:40]!r} is not one of target, non-target, new"
    node_text = r.get("node", "").lower()
    if node_text not in YES + NO:
        return f"node {r['node'][:40]!r} is not yes or no"
    mm = None
    if r.get("mm"):
        try:
            mm = float(_number(r["mm"], sep))
        except ValueError as err:
            msg = str(err)
            return f"mm {msg}" if "separator" in msg else f"mm {r['mm'][:40]!r} is not a number"
        if not math.isfinite(mm):
            return f"mm {r['mm'][:40]!r} is not a finite number"
        if mm < 0:
            return f"mm {r['mm'][:40]!r} is below 0"
    state = " ".join(r.get("state", "").lower().split())
    allowed = role_states[role]
    if state and state not in allowed:
        return (f"state {r['state'][:40]!r} is not one of {', '.join(allowed)} for a {role} "
                "lesion")
    state = state or ("present" if role != "target" else "measured" if mm is not None else "")
    if role == "target" and mm is None and state in ("", "measured"):
        return ("a target lesion needs its size in mm, or the state too small, absent or not "
                "evaluable")
    if state == "absent" and mm is not None:
        return "an absent lesion counts 0 mm: give no size, or the state measured"
    try:
        when = resolve_when(file, date=r.get("date"), day=r.get("day"), month=r.get("month"))
    except ValueError as err:
        return str(err)
    if when is None:
        return "no date, day or month"
    g = groups.setdefault(when, {"lesions": [], "rows": {}, "modalities": []})
    if lesion in g["rows"]:
        return f"lesion {lesion[:40]!r} is already given for this date (row {g['rows'][lesion]})"
    g["rows"][lesion] = n
    modality = " ".join(r.get("modality", "").split())
    if modality and modality not in g["modalities"]:
        g["modalities"].append(modality)
    g["lesions"].append({"id": lesion, "site": " ".join(r.get("site", "").split()), "role": role,
                         "node": node_text in YES, "mm": mm, "state": state})
    return None


def _accepts(filename: str, head: bytes) -> bool:
    first = _norm(_header(decode(head))[0].split("\n", 1)[0])
    return filename.lower().endswith((".csv", ".tsv", ".txt")) and "lesion" in first and (
        "role" in first)


ADAPTER = register(Adapter(
    KEY, "Lesion measurements (CSV)", _accepts, read, example=EXAMPLE,
    example_name="lesions.csv",
    about="one row per lesion per scan: date, lesion id, site, role (target, non-target, new), "
          "node, size in mm, state, modality; each date becomes one scan for the response "
          "workbench"))
