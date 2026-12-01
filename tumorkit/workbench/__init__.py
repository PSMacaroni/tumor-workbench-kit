"""Workbenches: one per test type. A workbench is a set of pure functions of a patient file
(what it found, what needs attention, what it rests on) plus the name of its page in an app.
Nothing here imports an app framework.

To add one: write a module in this package that ends with ``WORKBENCH = register(Workbench(...))``
and add its name to ``WORKBENCHES`` (docs/adding-a-workbench.md).
"""

from __future__ import annotations

import importlib
from collections.abc import Callable
from dataclasses import dataclass

WORKBENCHES = ("labs", "sequencing", "ctdna", "omics", "documents", "imaging", "response",
               "treatment", "evolution", "evidence",
               "crosstest")  # crosstest last: it reads across the others


def _no_methods() -> list:
    return []


@dataclass(frozen=True)
class Workbench:
    key: str
    title: str
    kinds: tuple       # the entry kinds it opens
    status: str        # implemented, experimentally validated or planned
    summary: Callable  # file -> {"headline": str, "lines": [str], "count": int}
    findings: Callable  # file -> [Finding]
    alerts: Callable   # file -> [Alert]
    methods: Callable = _no_methods  # -> [{"rule", "source", "status", "applies_to"}]
    page: str = ""     # "package.module:function" of its page, loaded only by an app


REGISTRY: dict[str, Workbench] = {}


def register(wb: Workbench) -> Workbench:
    REGISTRY[wb.key] = wb
    return wb


def load_all() -> dict[str, Workbench]:
    """Import every workbench in ``WORKBENCHES`` and return them in that order."""
    for name in WORKBENCHES:
        importlib.import_module(f"{__name__}.{name}")
    return {key: REGISTRY[key] for key in WORKBENCHES}


def for_kind(kind: str) -> Workbench | None:
    """The workbench that opens entries of this kind: when two list it, the first in
    ``WORKBENCHES`` (not whichever module happened to be imported first), then any other
    registered one."""
    order = [*WORKBENCHES, *(k for k in REGISTRY if k not in WORKBENCHES)]
    return next((REGISTRY[k] for k in order if k in REGISTRY and kind in REGISTRY[k].kinds), None)
