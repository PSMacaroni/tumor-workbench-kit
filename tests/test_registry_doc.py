"""The registry of sources: every row has a defined verdict, a license and a "checked" value."""

from __future__ import annotations

import re
from pathlib import Path

REGISTRY = Path(__file__).resolve().parent.parent / "docs" / "registry.md"
HEADER = ["Name", "What it is", "License or terms", "Access", "Verdict", "Serves", "Checked"]
VERDICTS = ("ship", "fetch", "local only", "avoid")
NOT_VERIFIED = "not verified on a primary page"


def _cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def _rows() -> list[dict[str, str]]:
    """Every data row of every table, keyed by the header; fails on a table with another header."""
    lines = REGISTRY.read_text(encoding="utf-8").splitlines()
    rows = []
    for i, line in enumerate(lines):
        if not line.startswith("|") or i + 1 >= len(lines) or not lines[i + 1].startswith("|---"):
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
        assert verdict.startswith(VERDICTS), f"{name}: verdict {row['Verdict']!r}"
        assert row["License or terms"], f"{name}: empty license cell"
        assert re.search(r"\b\d{4}-\d{2}\b", row["Checked"]), f"{name}: no date in Checked"


def test_the_stated_count_of_unverified_rows_is_current():
    rows = _rows()
    unverified = sum(NOT_VERIFIED in row["Checked"] for row in rows)
    stated = re.search(
        r"This registry has (\d+) rows; (\d+) of them are not verified",
        REGISTRY.read_text(encoding="utf-8"),
    )
    assert stated, "the count sentence near the top is missing"
    assert (int(stated[1]), int(stated[2])) == (len(rows), unverified), (
        f"{unverified} of {len(rows)} rows are not verified on a primary page; "
        f"the document says {stated[2]} of {stated[1]}"
    )
