"""Labs: each analyte's values over time, the latest against its reference interval, and rise
rules given as data. A rule names its source and the cancers that source covers, and is applied
only to files of those cancers."""

from __future__ import annotations

from dataclasses import dataclass

from tumorkit.model import (
    IMPLEMENTED,
    LITERATURE,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    show_date,
)
from tumorkit.workbench import Workbench, register


@dataclass(frozen=True)
class RiseRule:
    """A rise of ``pct`` percent or more over the previous value of one of ``analytes``, with
    the new value above its interval when ``needs_above_interval``. ``name`` is short and goes
    into the keys (``labs:<analyte>:rise:<name>``), so two rules on one analyte stay apart."""
    analytes: tuple
    pct: float
    needs_above_interval: bool
    source: Source
    cancers: tuple
    confirm: str     # what a rise still needs before it is trusted
    name: str

    def text(self) -> str:
        above = ", the new value above its reference interval" if self.needs_above_interval else ""
        return f"a rise of {self.pct:g} percent or more over the previous value{above}"


RULES = [RiseRule(("CA 15-3", "CEA", "CA 27.29"), 25.0, True,
                  Source(LITERATURE, "EGTM breast cancer recommendations (egtm.eu; Molina et al., "
                         "Tumour Biol 2005)"),
                  ("breast",), "confirm with a second specimen within a month", "EGTM breast")]


def rise_rules_for(cancer: str) -> list[RiseRule]:
    """The rise rules whose source covers ``cancer``."""
    return [r for r in RULES if cancer in r.cancers]


def _flag(value, low, high) -> str:
    if low is None and high is None:
        return "no interval"
    if high is not None and value > high:
        return "high"
    if low is not None and value < low:
        return "low"
    return "in range"


def series(file: PatientFile) -> dict[str, list[dict]]:
    """Each analyte's values in date order (undated last)."""
    out: dict[str, list[dict]] = {}
    for e in by_date(x for x in file.active if x.kind == "lab"):
        d = e.details
        out.setdefault(d.get("analyte") or e.name, []).append({
            "date": e.date, "value": d["value"], "unit": d.get("unit", ""), "low": d.get("low"),
            "high": d.get("high"), "ref_source": d.get("ref_source", ""),
            "ref_cite": d.get("ref_cite", ""), "entry_id": e.id,
            "flag": _flag(d["value"], d.get("low"), d.get("high"))})
    return out


def _interval(p: dict) -> str:
    """The interval and where it came from: the lab report's own, or the reference table's."""
    low, high = p["low"], p["high"]
    if low is None and high is None:
        return "no reference interval given"
    span = (f"{low:g} to {high:g}" if low is not None and high is not None
            else f"below {high:g}" if high is not None else f"above {low:g}")
    cite = f" ({p['ref_cite']})" if p["ref_cite"] else ""
    where = {"the lab report": ", the lab report's own interval",
             "reference table": f", from the reference table{cite}"}.get(
        p["ref_source"], f", source not stated{cite}")
    return f"reference {span}{where}"


def _dated(points: list[dict]) -> list[dict]:
    return [p for p in points if p["date"]]


def _rises(file: PatientFile) -> list[tuple]:
    """(analyte, rule, previous point, latest point, percent) for each rise a rule finds."""
    out = []
    for analyte, points in series(file).items():
        dated = _dated(points)
        if len(dated) < 2:
            continue
        before, after = dated[-2], dated[-1]
        if before["unit"] != after["unit"] or before["value"] <= 0:
            continue
        pct = (after["value"] - before["value"]) / before["value"] * 100
        for rule in rise_rules_for(file.cancer):
            if (analyte in rule.analytes and pct >= rule.pct
                    and (not rule.needs_above_interval or after["flag"] == "high")):
                out.append((analyte, rule, before, after, pct))
    return out


def findings(file: PatientFile) -> list[Finding]:
    out = []
    for analyte, points in series(file).items():
        p = (_dated(points) or points)[-1]
        out.append(Finding(
            f"labs:{analyte}:latest",
            f"{analyte} {p['value']:g} {p['unit']} on {show_date(file, p['date'])} "
            f"({p['flag']}; {_interval(p)}).",
            OBSERVED, "labs", (p["entry_id"],),
            {"value": p["value"], "unit": p["unit"], "ref_source": p["ref_source"],
             "ref_cite": p["ref_cite"]}))
    for analyte, rule, before, after, pct in _rises(file):
        out.append(Finding(
            f"labs:{analyte}:rise:{rule.name}",
            f"{analyte} rose {pct:.0f} percent, from {before['value']:g} to {after['value']:g} "
            f"{after['unit']} ({show_date(file, before['date'])} to "
            f"{show_date(file, after['date'])}; {_interval(after)}).",
            OBSERVED, "labs", (before["entry_id"], after["entry_id"]), {"value": pct,
                                                                        "unit": "percent"}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    return [Alert(
        f"{analyte} rose {pct:.0f} percent to {after['value']:g} {after['unit']} "
        f"({_interval(after)})",
        OBSERVED, rule.text(), rule.source, after["date"], "moderate",
        f"One rise in one specimen; {rule.confirm}.", 2, ("labs", after["entry_id"]),
        f"labs:{analyte}:rise:{rule.name}")
        for analyte, rule, _before, after, pct in _rises(file)]


def summary(file: PatientFile) -> dict:
    s = series(file)
    if not s:
        return {"headline": "No lab results", "lines": [], "count": 0}
    outside = sum((_dated(v) or v)[-1]["flag"] in ("high", "low") for v in s.values())
    return {"headline": f"{count(len(s), 'analyte', 'analytes')}, {outside} outside the "
                        "reference interval",
            "lines": [f.text for f in findings(file)], "count": sum(len(v) for v in s.values())}


def methods() -> list[dict]:
    return [{"rule": "the latest value against the reference interval printed on the lab report, "
                     "else the kit's reference table (each value says which)",
             "source": None, "status": IMPLEMENTED, "applies_to": "every cancer"}] + [
        {"rule": f"{r.name}: {r.text()}; it compares the latest two dated values",
         "source": r.source, "status": IMPLEMENTED,
         "applies_to": f"{', '.join(r.analytes)} in {', '.join(r.cancers)} cancer"}
        for r in RULES]


WORKBENCH = register(Workbench(
    key="labs", title="Labs", kinds=("lab",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.labs:render"))
