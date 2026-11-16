"""Sequencing: variants across samples, first and last seen, allele fraction over time, and an
alert when a variant is seen for the first time after the first sample."""

from __future__ import annotations

from tumorkit.model import (
    IMPLEMENTED,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    by_date,
    count,
    show_date,
)
from tumorkit.workbench import Workbench, register

FIRST_SEEN_LATER = "first seen after the first sequenced sample"


def _samples(file: PatientFile) -> list:
    return by_date(e for e in file.active if e.kind == "sequencing")


def variants(file: PatientFile) -> list[dict]:
    """Variants grouped by (gene, change) across samples in date order. First and last seen come
    from dated samples only; a variant seen only in undated ones has None for both."""
    out: dict[tuple, dict] = {}
    for e in _samples(file):
        for v in e.details.get("variants", []):
            row = out.setdefault((v["gene"], v["change"]), {
                "gene": v["gene"], "change": v["change"], "consequence": v.get("consequence", ""),
                "first_seen": None, "last_seen": None, "samples": [], "vafs": [],
                "entry_ids": []})
            if e.date:
                row["first_seen"] = row["first_seen"] or e.date
                row["last_seen"] = e.date
            row["samples"].append(e.details.get("sample") or e.name)
            row["vafs"].append(v.get("vaf"))
            row["entry_ids"].append(e.id)
    return list(out.values())


def findings(file: PatientFile) -> list[Finding]:
    total = len(_samples(file))
    out = []
    for v in variants(file):
        vafs = [f"{x:.2f}" for x in v["vafs"] if x is not None]
        fraction = f"; allele fraction {', then '.join(vafs)}" if vafs else ""
        # written with spaces ("Missense Mutation"); the stored details keep the file's spelling
        kind = f" ({v['consequence'].replace('_', ' ')})" if v["consequence"] else ""
        out.append(Finding(
            f"seq:{v['gene']}:{v['change']}",
            f"{v['gene']} {v['change']}{kind} seen in {len(v['samples'])} of {total} samples, "
            f"first {show_date(file, v['first_seen'])}, last {show_date(file, v['last_seen'])}"
            f"{fraction}.",
            OBSERVED, "sequencing", tuple(v["entry_ids"]),
            {"value": v["vafs"][-1]} if v["vafs"][-1] is not None else {}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    samples = _samples(file)
    if not samples:
        return []
    first = samples[0]
    panel = first.details.get("panel")
    out = []
    for v in variants(file):
        if not (first.date and v["first_seen"] and v["first_seen"] > first.date):
            continue   # seen on the first sample's date, or a date is missing
        missed = panel is not None and v["gene"] not in panel
        why = (f"The first sample's panel did not cover {v['gene']}, so it was not looked for "
               "there." if missed else
               "Seen in a later sample only; the first sample may have held it below what the "
               "assay detects.")
        out.append(Alert(
            f"{v['gene']} {v['change']} first seen in sample {v['samples'][0]} "
            f"({show_date(file, v['first_seen'])}), not in the first sample "
            f"{first.details.get('sample') or first.name} ({show_date(file, first.date)})",
            OBSERVED, FIRST_SEEN_LATER, None, v["first_seen"], "weak" if missed else "moderate",
            why, 3, ("sequencing", v["entry_ids"][0]), f"seq:{v['gene']}:{v['change']}:new"))
    return out


def summary(file: PatientFile) -> dict:
    n = len(_samples(file))
    if not n:
        return {"headline": "No sequencing", "lines": [], "count": 0}
    found = findings(file)
    later = len(alerts(file))
    return {"headline": f"{count(len(found), 'variant', 'variants')} in "
                        f"{count(n, 'sample', 'samples')}, {later} first seen later",
            "lines": [f.text for f in found], "count": n}


def methods() -> list[dict]:
    return [{"rule": f"a variant {FIRST_SEEN_LATER}", "source": None, "status": IMPLEMENTED,
             "applies_to": "every cancer"}]


WORKBENCH = register(Workbench(
    key="sequencing", title="Sequencing", kinds=("sequencing",), status=IMPLEMENTED,
    summary=summary, findings=findings, alerts=alerts, methods=methods,
    page="app.views.sequencing:render"))
