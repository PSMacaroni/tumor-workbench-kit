"""The registry of sources: every row has a defined verdict, a license and a "checked" value."""

from __future__ import annotations

import re
from pathlib import Path

REGISTRY = Path(__file__).resolve().parent.parent / "docs" / "registry.md"
HEADER = ["Name", "What it is", "License or terms", "Access", "Verdict", "Serves", "Checked"]
VERDICT = re.compile(r"(ship|fetch|local only|avoid)(?![\w-])")
SEPARATOR = re.compile(r"\|\s*:?-+")
PRIMARY = "2026-11-16, primary page"
NOT_VERIFIED = "2026-11-16, not verified on a primary page"
EARLIER = "2026-10, earlier check, not re-read"
NO_LICENSE = {"", "-", "—", "n/a", "na", "none", "tbd"}


def _cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def _rows() -> list[dict[str, str]]:
    """Every data row of every table, keyed by the header; fails on a table with another header."""
    lines = REGISTRY.read_text(encoding="utf-8").splitlines()
    rows = []
    for i, line in enumerate(lines):
        if not line.startswith("|") or i + 1 >= len(lines) or not SEPARATOR.match(lines[i + 1]):
            continue
        assert _cells(line) == HEADER, f"line {i + 1}: a table with another header: {line}"
        for row in lines[i + 2 :]:
            if not row.startswith("|"):
                break
            cells = _cells(row)
            assert len(cells) == len(HEADER), f"wrong number of cells: {row[:60]}"
            rows.append(dict(zip(HEADER, cells, strict=True)))
    return rows


def test_registry_exists_and_has_rows():
    assert REGISTRY.is_file()
    assert len(_rows()) > 50


def test_every_row_has_a_defined_verdict_a_license_and_a_check():
    for row in _rows():
        name = row["Name"]
        verdict = row["Verdict"].replace("*", "").lower()
        assert VERDICT.match(verdict), f"{name}: verdict {row['Verdict']!r}"
        assert row["License or terms"].lower() not in NO_LICENSE, f"{name}: no license"
        assert row["Checked"].startswith((PRIMARY, NOT_VERIFIED, EARLIER)), (
            f"{name}: Checked {row['Checked']!r} is not a form the legend defines"
        )


def test_the_stated_counts_are_current():
    rows = _rows()
    counts = tuple(sum(r["Checked"].startswith(f) for r in rows) for f in (PRIMARY, EARLIER))
    unverified = sum(r["Checked"].startswith(NOT_VERIFIED) for r in rows)
    actual = (len(rows), *counts, unverified)
    stated = re.search(
        r"This registry has (\d+) rows: (\d+) were read on a primary page on 2026-11-16, "
        r"(\d+) rest on a check in October 2026 that was not repeated, and (\d+) are not "
        r"verified on a primary page\.",
        " ".join(REGISTRY.read_text(encoding="utf-8").split()),
    )
    assert stated, "the count sentence near the top is missing"
    assert tuple(int(n) for n in stated.groups()) == actual, (
        f"{unverified} of {len(rows)} rows are not verified on a primary page "
        f"({counts[0]} primary, {counts[1]} earlier check); "
        f"the document says {', '.join(stated.groups())}"
    )
