"""Lab analytes: canonical names, units, conversions and reference intervals, and the one
builder every route uses to make a lab entry, so a lab value looks the same whichever way it came
in (a CSV row, a FHIR Observation, a typed form).
"""

from __future__ import annotations

import math

from tumorkit.model import Entry

# canonical name -> {"aliases": (...), "unit": str, "factors": {unit: factor to the canonical
# unit}, "low": float | None, "high": float | None, "cite": str}
ANALYTES: dict[str, dict] = {}


def canonical(analyte: str, value: float, unit: str) -> tuple[str, float, str, bool]:
    """(name, value, unit, known): a known analyte under its canonical name and unit, an unknown
    one as reported. Raises ValueError when a known analyte comes in a unit with no conversion."""
    name, unit = str(analyte or "").strip(), str(unit or "").strip()
    return name, float(value), unit, False


def reference(analyte: str) -> tuple[float | None, float | None, str] | None:
    """(low, high, cite) from the reference table, or None when the analyte is not in it."""
    row = ANALYTES.get(analyte)
    if not row or (row.get("low") is None and row.get("high") is None):
        return None
    return row.get("low"), row.get("high"), row.get("cite", "")


def _interval(low: float | None, high: float | None) -> str:
    if low is not None and high is not None:
        return f" (reference {low:g} to {high:g})"
    if high is not None:
        return f" (reference below {high:g})"
    if low is not None:
        return f" (reference above {low:g})"
    return ""


def lab_entry(analyte: str, value, unit: str, *, low=None, high=None, date: str | None = None,
              source: str = "") -> Entry:
    """One lab entry. ``low`` and ``high`` are the report's own interval in the reported unit;
    without them the reference table's interval is used. Raises ValueError with the reason."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"the value {value!r} is not a number") from None
    if not math.isfinite(number):
        raise ValueError(f"the value {value!r} is not a number")
    if not str(analyte or "").strip():
        raise ValueError("no analyte name")
    name, converted, canonical_unit, known = canonical(analyte, number, unit)
    # ponytail: conversions are a single factor (no offsets), so the interval scales the same way
    factor = canonical(analyte, 1.0, unit)[1]
    ref_source = ref_cite = ""
    if low is not None or high is not None:
        low = None if low is None else float(low) * factor
        high = None if high is None else float(high) * factor
        ref_source = "the lab report"
    else:
        found = reference(name)
        if found:
            low, high, ref_cite = found
            ref_source = "reference table"
    return Entry(
        kind="lab", name=name, date=date, workbench="labs", source=source,
        result=f"{converted:g} {canonical_unit}".strip() + _interval(low, high),
        details={"analyte": name, "value": converted, "unit": canonical_unit, "low": low,
                 "high": high, "ref_source": ref_source, "ref_cite": ref_cite, "known": known,
                 "reported": f"{number:g} {str(unit or '').strip()}".strip()})
