"""The kit's read-only tools behind two doors: a JSON API over HTTP (``http.py``) and a Model
Context Protocol server over stdio (``mcp.py``). See docs/serve.md.

This module is the guardrail both doors share. Every answer comes from ``tools.call``,
``cohort`` or ``Store``; a door adds nothing to a result and takes nothing from it. A file of
kind local is never served to a caller that is not on this machine, and never over MCP (an MCP
client hands what it reads to a language model, usually a remote service): the rule of
``note.REMOTE_OK``. A patient id is looked up among the ids the store holds and only then given
to ``Store.load``; this code never turns it into a path.
"""

from __future__ import annotations

import json
import math

from tumorkit import cohort
from tumorkit.agent import tools
from tumorkit.agent.note import REMOTE_OK
from tumorkit.model import PatientFile

MAX_BODY = 64 * 1024   # bytes of a request body or of one MCP line
QUOTE = tools.QUOTE    # characters of a caller's text quoted back
LOCAL_REMOTE = ("this file holds local data and is not served to a caller that is not on this "
                "machine")
LOCAL_MCP = "this file holds local data and is not served over MCP"
UNKNOWN = "patient: no file with this id in the store"
UNREADABLE = "this file cannot be read (the app's import page lists why)"
ROW_KEYS = ("id", "title", "cancer", "kind", "versions", "alerts", "problem")


def allowed(file: PatientFile, remote: bool, mcp: bool = False) -> str | None:
    """None when ``file`` may be served, else the reason. ``remote``: the caller is not on this
    machine. ``mcp``: the caller is an MCP client, which counts as remote."""
    if file.kind in REMOTE_OK:
        return None
    if mcp:
        return LOCAL_MCP
    return LOCAL_REMOTE if remote else None


def patients(store, remote: bool, mcp: bool = False) -> dict:
    """One row per readable file that ``allowed`` lets through (``ROW_KEYS`` of ``cohort.row``),
    and how many files were left out: unreadable, or holding local data. A file left out is
    counted, never named. ``alerts`` is ``cohort.row``'s count: the open alerts, those raised on
    the file's latest version (review marks are not read); None when a workbench cannot read the
    file, and ``problem`` then says why."""
    files = cohort.load(store)
    rows, local = [], 0
    for f in files:
        if allowed(f, remote, mcp):
            local += 1
            continue
        r = cohort.row(f)
        rows.append({k: r[k] for k in ROW_KEYS})
    return {"patients": rows,
            "left_out": {"unreadable": len(store.ids()) - len(files), "local": local},
            **({"note": LOCAL_MCP if mcp else LOCAL_REMOTE} if local else {})}


def _refusal(name, why: str, error: str, patient: str | None = None) -> dict:
    out = {"tool": str(name)[:QUOTE], "error": error, "refs": [], "refused": why}
    return {**out, "patient": patient} if patient else out


def run(store, patient_id, name, args, remote: bool, mcp: bool = False) -> dict:
    """``tools.call`` on the file the store holds under ``patient_id``, when ``allowed`` lets it
    through; its result untouched. Never raises: an unknown id, an unreadable file and a refused
    file each come back as ``{"tool", "error", "refs": [], "refused"}`` with ``refused`` one of
    unknown, unreadable, local. Only a refused file is named, by its id."""
    try:
        known = isinstance(patient_id, str) and patient_id in store.ids()
    except OSError:
        known = False
    if not known:
        return _refusal(name, "unknown", UNKNOWN)
    try:
        file = store.load(patient_id)
    except Exception:  # noqa: BLE001  a damaged or hand-edited file
        return _refusal(name, "unreadable", UNREADABLE)
    reason = allowed(file, remote, mcp)
    if reason:
        return _refusal(name, "local", reason, patient_id)
    return tools.call(file, name, args)


def _no_constant(word: str):
    raise ValueError(f"{word} is not a number JSON allows")


def _finite_float(text: str) -> float:
    x = float(text)
    if not math.isfinite(x):
        raise ValueError("a number too large for a float")
    return x


def read_json(text: str):
    """``text`` parsed as JSON; NaN, Infinity and a number that overflows (1e999) refused.
    Raises ValueError on anything that is not JSON, nested too deeply included."""
    try:
        return json.loads(text, parse_constant=_no_constant, parse_float=_finite_float)
    except RecursionError:
        raise ValueError("nested too deeply") from None
