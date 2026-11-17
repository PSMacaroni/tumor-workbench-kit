"""ctDNA: tracked variants' allele fractions across blood draws, read against the assay's
detection limit; how they moved on treatment (molecular response, not the RECIST response of the
response workbench); variants that appear for the first time; where a plasma variant may come
from (the tumor, or blood cells: clonal hematopoiesis); and, for a cancer that has them, what a
published trial studied when a variant like this one appeared.

It reads only sequencing entries whose ``sample_type`` is plasma, and only dated ones. "Not
detected" is said only where the sample states it looked for the variant (``tracked``, a found
variant, or a ``panel`` that lists the gene). Every call is a rule on observed allele fractions;
the rising, falling, cleared and flat thresholds are placeholders (``ctdna_rules``). Nothing here
says to change treatment. Adapted from MuFFLe++ ``workbench/ctdna.py``.
"""

from __future__ import annotations

from datetime import date

from tumorkit import dna, drugs, genesets
from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    LITERATURE,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    Source,
    by_date,
    count,
    finite,
    show_date,
)
from tumorkit.workbench import Workbench, register
from tumorkit.workbench import ctdna_rules as rules

DETECTED, NOT_DETECTED, NEW, RISING, FALLING, STABLE, CLEARED = (
    "detected", "not detected", "new", "rising", "falling", "stable", "cleared")
NOT_ON_ASSAY, NOT_STATED = "not on the assay", "coverage not stated"
FLAGGED = (NEW, RISING, FALLING, CLEARED)  # calls that get a pointer C1..Cn
TUMOR_MATCHED, POSSIBLE_CH, NOT_IN_TUMOR = (
    "tumor-matched", "possible clonal hematopoiesis", "not in the tumor sequencing")
NOT_COMPUTABLE = "not computable"
PROGRESSION_EVENTS = ("progression", "recurrence")


def pct(x) -> str:
    """A fraction as the page writes it: 0.004 -> "0.4%"."""
    return f"{100 * x:.3g}%" if finite(x) else ""


def _pairs(items) -> list[dict]:
    """The gene-and-change objects of a details list; anything else is skipped."""
    if not isinstance(items, (list, tuple)):
        return []
    return [v for v in items if isinstance(v, dict) and isinstance(v.get("gene"), str)
            and isinstance(v.get("change"), str)]


def draws(file: PatientFile) -> list:
    """The active, dated plasma samples, oldest first (an undated one cannot be placed)."""
    return [e for e in dna.samples(file, "plasma") if e.date]


def _limit(entry) -> tuple[float, str]:
    """(the detection limit, "assay" when the sample states it, else "placeholder")."""
    x = entry.details.get("detection_limit")
    return (x, "assay") if finite(x) and 0 < x < 1 else (rules.DEFAULT_LIMIT, "placeholder")


def _cell(entry, gene: str, change: str) -> dict:
    """What one sample says about one variant: whether it looked (True, False, or None when it
    does not state what it looked for), the found variant (or None) and its allele fraction."""
    d = entry.details
    found = next((v for v in _pairs(d.get("variants"))
                  if v["gene"] == gene and v["change"] == change), None)
    tracked = {(t["gene"], t["change"]) for t in _pairs(d.get("tracked"))}
    panel = d.get("panel")
    genes = ({g for g in panel if isinstance(g, str)} if isinstance(panel, (list, tuple))
             else set())
    if found is not None or (gene, change) in tracked or gene in genes:
        covered = True
    else:
        covered = False if tracked or genes else None
    vaf = found.get("vaf") if found is not None else None
    vaf = vaf if finite(vaf) and 0 <= vaf <= 1 else None
    reads = (found.get("alt"), found.get("depth")) if found is not None else (None, None)
    return {"covered": covered, "found": found is not None, "vaf": vaf,
            "interval": dna.wilson(*reads)}


def _variants(samples) -> list[tuple]:
    """Every (gene, change) the plasma samples track or find, in the order first named."""
    out = {}
    for e in samples:
        for v in _pairs(e.details.get("tracked")) + _pairs(e.details.get("variants")):
            out.setdefault((v["gene"], v["change"]), None)
    return list(out)


def series(file: PatientFile) -> list[dict]:
    """One row per variant per plasma draw, in date order: the allele fraction against the
    detection limit, the call with its rule, the treatments given that day and the variant's
    origin. Pointers C1..Cn on every new, rising, falling or cleared call."""
    samples = draws(file)
    where = {(o["gene"], o["change"]): o for o in origins(file)}
    rows = []
    for gene, change in _variants(samples):
        prev, seen, below, earlier = None, False, 0, False
        for e in samples:
            c = _cell(e, gene, change)
            limit, limit_source = _limit(e)
            ratio = None
            detected = c["covered"] is True and c["found"] and (
                c["vaf"] is None or c["vaf"] >= limit)
            if c["covered"] is not True:
                call = NOT_ON_ASSAY if c["covered"] is False else NOT_STATED
                rule = ("the sample lists what its assay looked for, and not this variant or its "
                        "gene" if call == NOT_ON_ASSAY else
                        "the sample does not state what its assay looked for, so an absence here "
                        "is not a \"not detected\"")
            elif not detected:
                below += seen
                call = CLEARED if seen and below >= rules.CLEAR_SAMPLES else NOT_DETECTED
                rule = (f"reported at {pct(c['vaf'])}, below the detection limit of {pct(limit)}"
                        if c["found"] else f"below the detection limit of {pct(limit)}")
                if seen:
                    rule += (f"; {below} consecutive covered draws after detection "
                             f"({rules.CLEAR_SAMPLES} needed to call it cleared)")
            elif not seen or below:
                call = NEW if earlier else DETECTED
                rule = (f"detected after {below} covered draw(s) below the limit" if below else
                        "detected after earlier covered draws below the limit" if earlier else
                        "detected at the first covered draw")
            elif prev is None or c["vaf"] is None:
                call, rule = DETECTED, "detected; no allele fraction to compare with the last one"
            else:
                ratio = c["vaf"] / prev
                call = (RISING if ratio >= rules.RISE_FACTOR else
                        FALLING if ratio <= rules.FALL_FACTOR else STABLE)
                rule = (f"{ratio:.2g}x the previous detected value (rising at "
                        f"{rules.RISE_FACTOR:g}x or more, falling at {rules.FALL_FACTOR:g}x or "
                        "less: placeholders)")
            if detected:
                prev, seen, below = c["vaf"], True, 0
            earlier = earlier or c["covered"] is True
            o = where.get((gene, change), {})
            rows.append({
                "entry_id": e.id, "date": e.date, "gene": gene, "change": change,
                "vaf": c["vaf"], "interval": c["interval"], "detected": detected,
                "limit": limit, "limit_source": limit_source, "call": call, "rule": rule,
                "ratio": ratio, "therapy": [t.name for t in drugs.on(file, e.date)],
                "origin": o.get("origin", NOT_IN_TUMOR), "in_picture": o.get("in_picture", True),
                "pointer": ""})
    rows.sort(key=lambda r: (r["date"], r["gene"], r["change"]))
    n = 0
    for r in rows:
        if r["call"] in FLAGGED:
            n += 1
            r["pointer"] = f"C{n}"
    return rows


def _ch_genes(cancer: str) -> tuple:
    return tuple(genesets.CH_GENES.get("general", ())) + tuple(genesets.CH_GENES.get(cancer, ()))


def origins(file: PatientFile) -> list[dict]:
    """Where each plasma variant may come from, as far as this record can say: found in the
    tumor's sequencing (tissue, or a sample whose type is not stated); not found there and in a
    gene most often mutated in clonal hematopoiesis (kept out of the tumor picture until matched
    white-cell sequencing); or neither (kept, origin unconfirmed). Also whether its allele
    fraction stayed flat across draws (a placeholder ratio)."""
    samples = draws(file)
    tissue = [e for e in dna.samples(file, ("tissue", "")) if not dna.is_copy_number(e)]
    ch = _ch_genes(file.cancer)
    out = []
    for gene, change in _variants(samples):
        hits = [e for e in tissue if any(v["gene"] == gene and v["change"] == change
                                         for v in _pairs(e.details.get("variants")))]
        found = [c["vaf"] for e in samples
                 for c in (_cell(e, gene, change),) if c["covered"] and c["found"]
                 and c["vaf"] is not None and c["vaf"] >= _limit(e)[0]]
        flat = (len(found) >= rules.STABLE_MIN and min(found) > 0
                and max(found) / min(found) < rules.STABLE_RATIO)
        row = {"gene": gene, "change": change, "flat": flat,
               "pattern": (f"flat across {len(found)} draws ({pct(min(found))} to "
                           f"{pct(max(found))}; ratio under {rules.STABLE_RATIO:g}, a "
                           "placeholder)" if flat else "")}
        if hits:
            when = ", ".join(show_date(file, e.date) + ("" if dna.sample_type(e) else
                                                        " (sample type not stated)")
                             for e in hits)
            row.update(origin=TUMOR_MATCHED, in_picture=True, source=rules.CH_SOURCE,
                       why=f"found in the tumor's sequencing ({when}); in blood it is still not "
                           "proven tumor-derived without matched white-cell sequencing")
        else:
            panels = [e.details.get("panel") for e in tissue]
            tested = ("the record holds no tumor sequencing" if not tissue else
                      "not found in the tumor's sequencing, whose genes tested are not stated"
                      if any(not isinstance(p, (list, tuple)) for p in panels) else
                      f"{gene} was on the tumor's panel and not found"
                      if any(gene in p for p in panels) else
                      f"{gene} was not on the tumor's panel, so the tissue cannot say")
            if gene in ch:
                row.update(origin=POSSIBLE_CH, in_picture=False, source=rules.CH_SOURCE,
                           why=f"{tested}; {gene} is among the genes most often mutated in "
                               "clonal hematopoiesis: kept out of the tumor picture until "
                               "matched white-cell sequencing")
            else:
                row.update(origin=NOT_IN_TUMOR, in_picture=True, source=rules.CH_SOURCE,
                           why=f"{tested}: it may have arisen after the biopsy, sit in another "
                               "lesion, or come from blood cells; kept in the tumor picture, "
                               "origin unconfirmed")
        out.append(row)
    return out


def _baseline(file: PatientFile, samples: list, on) -> tuple:
    """(the baseline draw for an on-treatment draw, how it was chosen): the last draw on or
    before the start of the latest treatment given that day, else the first draw."""
    given = drugs.on(file, on.date)
    if not given:
        first = samples[0]
        return (first if first is not on else None,
                "the first plasma draw (no treatment recorded at the later draw)")
    start = max(given, key=lambda t: t.date)
    before = [d for d in samples if d.date <= start.date and d is not on]
    return (before[-1] if before else None,
            f"the last draw on or before the start of {start.name} "
            f"({show_date(file, start.date)})")


def _met(before, after, clearance) -> tuple[dict, str]:
    fall = round((before - after) / before, 9)
    met = {name: fall >= share for name, share in rules.MR_BANDS if name != "MR100"}
    met["MR100"] = clearance
    words = [f"{k} {'met' if v else 'not met' if v is False else 'not applicable'}"
             for k, v in met.items()]
    return met, ", ".join(words) + " (no consensus definition)"


def response(file: PatientFile) -> list[dict]:
    """Molecular response (ctDNA), draw by draw: the percent change from a baseline draw in the
    maximum allele fraction of the tumor-picture variants covered at both draws, and in the
    tumor fraction when both draws state one, with the MR50, MR90 and MR100 (clearance)
    definitions side by side. Not the RECIST response of the response workbench; no consensus
    definition exists."""
    samples = draws(file)
    picture = {(o["gene"], o["change"]) for o in origins(file) if o["in_picture"]}
    out = []
    for on in samples[1:]:
        base, basis = _baseline(file, samples, on)
        if base is None:
            continue
        common = {"baseline_id": base.id, "on_id": on.id, "baseline_date": base.date,
                  "on_date": on.date, "basis": basis, "source": rules.MR_SOURCE}
        cells = [(_cell(base, g, c), _cell(on, g, c)) for g, c in sorted(picture)]
        both = [(b, a) for b, a in cells if b["covered"] and a["covered"]]

        def level(cell, entry):
            ok = cell["found"] and (cell["vaf"] is None or cell["vaf"] >= _limit(entry)[0])
            return None if ok and cell["vaf"] is None else cell["vaf"] if ok else 0.0

        before = [level(b, base) for b, _ in both]
        after = [level(a, on) for _, a in both]
        row = {**common, "metric": "maximum allele fraction", "before": None, "after": None,
               "change_pct": None, "met": {}, "variants": len(both)}
        if not both:
            row["band"] = f"{NOT_COMPUTABLE}: no tumor-picture variant covered at both draws"
        elif None in before or None in after:
            row["band"] = f"{NOT_COMPUTABLE}: a detected variant has no allele fraction"
        elif max(before) == 0:
            row["band"] = f"{NOT_COMPUTABLE}: nothing detected at the baseline draw"
        else:
            row.update(before=max(before), after=max(after),
                       change_pct=100 * (max(after) - max(before)) / max(before))
            row["met"], row["band"] = _met(max(before), max(after), max(after) == 0)
        out.append(row)
        tf = (base.details.get("tumor_fraction"), on.details.get("tumor_fraction"))
        if all(finite(x) and 0 <= x <= 1 for x in tf):
            row = {**common, "metric": "tumor fraction", "before": tf[0], "after": tf[1],
                   "change_pct": None, "met": {}, "variants": None}
            if tf[0] == 0:
                row["band"] = f"{NOT_COMPUTABLE}: the assay estimated no tumor fraction at baseline"
            else:
                row["change_pct"] = 100 * (tf[1] - tf[0]) / tf[0]
                row["met"], row["band"] = _met(tf[0], tf[1], None)  # 0 is "none estimated"
            out.append(row)
    return out


def _progressions(file: PatientFile) -> list[tuple]:
    """(date, what) of each progression the record states: an imaging read of progression, or
    a progression or recurrence event."""
    out = []
    for e in file.active:
        if not e.date:
            continue
        read = e.details.get("read") if e.kind == "imaging" else None
        if isinstance(read, dict) and read.get("status") == "progression":
            out.append((e.date, f"imaging read of progression ({e.name})"))
        if e.kind == "event" and e.details.get("type") in PROGRESSION_EVENTS:
            out.append((e.date, f"{e.details['type']} recorded ({e.name})"))
    return sorted(out)


def triggers(file: PatientFile) -> list[dict]:
    """Each call that matches a trial trigger of this file's cancer (``ctdna_rules.TRIGGERS``),
    with what the trial studied beside what this record shows. A hypothesis for clinician review:
    it never says to change treatment. Another cancer has none."""
    out = []
    rows = series(file)
    for t in rules.TRIGGERS.get(file.cancer, ()):
        for r in rows:
            if r["gene"] != t["gene"] or r["call"] not in t["calls"]:
                continue
            given = drugs.on(file, r["date"])
            names = [g.name for g in given]
            classes = set()
            for g in given:
                listed = [x for x in g.details.get("drugs", []) if isinstance(x, str)] if (
                    isinstance(g.details.get("drugs"), (list, tuple))) else []
                classes |= drugs.classes(" ".join([g.name, *listed]), file.cancer)
            applies = t["under_class"] in classes
            prior = [p for p in _progressions(file) if p[0] <= r["date"]]
            later = by_date(e for e in file.active if e.kind == "treatment" and e.date
                            and e.date > r["date"])
            earlier = [e for e in draws(file) if e.date < r["date"]]
            intents = sorted({g.details["intent"] for g in given
                              if isinstance(g.details.get("intent"), str) and g.details["intent"]})
            record = {
                "on": ", ".join(names) or "no treatment recorded that day",
                "intent": ", ".join(intents) or "intent not stated",
                "progression": (f"{prior[-1][1]} on {show_date(file, prior[-1][0])}" if prior
                                else "no progression recorded at or before this draw"),
                "monitoring": (count(len(earlier), "earlier plasma draw", "earlier plasma draws")
                               + f"; detection limit {pct(r['limit'])} ({r['limit_source']})"),
                "next": (f"{show_date(file, later[0].date)}: {later[0].name}" if later else
                         "no later treatment recorded")}
            when = show_date(file, r["date"])
            what = (f"{r['gene']} {r['change']} {r['call']} on {when} while on {', '.join(names)}: "
                    f"{t['what']}, the situation these trials studied" if applies else
                    f"{r['gene']} {r['change']} {r['call']} on {when}, not on an "
                    f"{t['under_class']}: the situation these trials studied does not apply")
            out.append({
                "pointer": r["pointer"], "gene": r["gene"], "change": r["change"],
                "date": r["date"], "entry_id": r["entry_id"], "call": r["call"],
                "vaf": r["vaf"], "on": names, "applies": applies, "what": what,
                "compare": [(aspect, studied, record[k]) for aspect, studied, k in t["studied"]],
                "sources": list(t["sources"]), "evidence": HYPOTHESIS,
                "use": "evidence for clinician review"})
    return out


def low_shedding(file: PatientFile) -> list[dict]:
    """Draws in which no tumor-matched variant the assay looked for was detected: there, the
    absence of every other variant says little (low tumor shedding gives false negatives)."""
    matched = {(o["gene"], o["change"]) for o in origins(file) if o["origin"] == TUMOR_MATCHED}
    out = []
    rows = series(file)
    for e in draws(file):
        here = [r for r in rows if r["entry_id"] == e.id and (r["gene"], r["change"]) in matched
                and r["call"] not in (NOT_ON_ASSAY, NOT_STATED)]
        if here and not any(r["detected"] for r in here):
            names = ", ".join(f"{r['gene']} {r['change']}" for r in here)
            out.append({"entry_id": e.id, "date": e.date, "evidence": OBSERVED,
                        "what": f"{show_date(file, e.date)}: no tumor-matched variant detected "
                                f"({names}): a \"not detected\" here may be low shedding, not "
                                "absence"})
    return out


def _marker_key(name) -> str:
    return "".join(ch for ch in name.lower() if ch.isalnum()) if isinstance(name, str) else ""


def lead_lag(file: PatientFile) -> list[dict]:
    """Each new or rising call against the next stated progression and the next value of the
    cancer's tumor marker above its reference limit, in days: the observed order of events in
    this record, not a validated lead time."""
    markers = {_marker_key(m) for m in rules.MARKERS.get(file.cancer, ())}
    flags = sorted((e.date, e.details.get("analyte"), e.details.get("value"))
                   for e in file.active
                   if e.kind == "lab" and e.date
                   and _marker_key(e.details.get("analyte")) in markers
                   and finite(e.details.get("value")) and finite(e.details.get("high"))
                   and e.details["value"] > e.details["high"])
    progressions = _progressions(file)
    out = []
    for r in series(file):
        if r["call"] not in (NEW, RISING) or not r["in_picture"]:
            continue
        prog = next((p for p in progressions if p[0] >= r["date"]), None)
        mark = next((m for m in flags if m[0] >= r["date"]), None)
        bits = [f"{_gap(file, r['date'], prog[0])} the {prog[1]} on {show_date(file, prog[0])}"
                ] if prog else []
        if mark:
            bits.append(f"{_gap(file, r['date'], mark[0])} {mark[1]} {mark[2]:g} above its "
                        f"reference limit on {show_date(file, mark[0])}")
        out.append({
            "pointer": r["pointer"], "gene": r["gene"], "change": r["change"],
            "date": r["date"], "call": r["call"], "progression_date": prog[0] if prog else None,
            "marker_date": mark[0] if mark else None, "evidence": OBSERVED,
            "what": f"{r['gene']} {r['change']} {r['call']} on {show_date(file, r['date'])} came "
                    + (" and ".join(bits) if bits else "with no later stated progression and no "
                       "later tumor marker above its limit in the record"),
            "caveat": "an observed order of events in this record, not a validated lead time"})
    return out


def _gap(file: PatientFile, a: str, b: str) -> str:
    days = (date.fromisoformat(b) - date.fromisoformat(a)).days
    return "on the same day as" if days == 0 else f"{count(days, 'day', 'days')} before"


# --- the workbench contract ---------------------------------------------------------------------


def _latest(rows: list[dict]) -> dict:
    """(gene, change) -> its last covered row (else its last row)."""
    out: dict = {}
    for r in rows:
        k = (r["gene"], r["change"])
        if r["call"] not in (NOT_ON_ASSAY, NOT_STATED) or k not in out:
            out[k] = r
    return out


def _state(r: dict) -> str:
    if r["detected"]:
        return pct(r["vaf"]) or "detected, no allele fraction given"
    if r["call"] in (NOT_ON_ASSAY, NOT_STATED):
        return r["call"]
    return f"not detected (limit {pct(r['limit'])})"


def findings(file: PatientFile) -> list[Finding]:
    rows = series(file)
    out = []
    for (gene, change), r in _latest(rows).items():
        mine = [x for x in rows if x["gene"] == gene and x["change"] == change]
        covered = [x for x in mine if x["call"] not in (NOT_ON_ASSAY, NOT_STATED)]
        hit = sum(x["detected"] for x in covered)
        detail = {"value": r["vaf"]} if r["detected"] and r["vaf"] is not None else {}
        if detail and r["interval"]:
            detail["uncertainty"] = list(r["interval"])
        out.append(Finding(
            f"ctdna:{gene}:{change}",
            f"{gene} {change} in plasma: {r['call']} on {show_date(file, r['date'])} "
            f"({_state(r)}); detected in {hit} of "
            f"{count(len(covered), 'covered draw', 'covered draws')}.",
            OBSERVED, "ctdna", tuple(x["entry_id"] for x in mine), detail))
    for o in origins(file):
        mine = [r for r in rows if (r["gene"], r["change"]) == (o["gene"], o["change"])]
        if o["origin"] == POSSIBLE_CH and any(r["detected"] for r in mine):
            out.append(Finding(
                f"ctdna:ch:{o['gene']}:{o['change']}",
                f"{o['gene']} {o['change']}: {POSSIBLE_CH} ({o['why']})"
                + (f"; {o['pattern']}" if o["pattern"] else "") + ".",
                HYPOTHESIS, "ctdna", (), {}))
    out += [Finding(f"ctdna:shedding:{s['date']}", s["what"] + ".", OBSERVED, "ctdna",
                    (s["entry_id"],), {}) for s in low_shedding(file)]
    for m in response(file):
        if m["change_pct"] is None:
            numbers = m["band"]
        else:
            numbers = (f"{pct(m['before'])} to {pct(m['after'])} ({m['change_pct']:+.0f}%); "
                       f"{m['band']}")
        out.append(Finding(
            f"ctdna:mr:{m['metric'].replace(' ', '-')}:{m['on_date']}",
            f"Molecular response, {m['metric']}, from {show_date(file, m['baseline_date'])} to "
            f"{show_date(file, m['on_date'])}: {numbers}.", OBSERVED, "ctdna",
            (m["baseline_id"], m["on_id"]),
            {"value": round(m["change_pct"], 1)} if m["change_pct"] is not None else {}))
    out += [Finding(f"ctdna:trigger:{t['gene']}:{t['change']}:{t['date']}",
                    f"{t['what']}; for clinician review.", HYPOTHESIS, "ctdna", (t["entry_id"],),
                    {}) for t in triggers(file)]
    return out


def alerts(file: PatientFile) -> list[Alert]:
    samples = draws(file)
    if not samples:
        return []
    last = samples[-1]
    out = []
    for r in series(file):
        if r["entry_id"] != last.id or r["call"] not in (NEW, RISING) or not r["in_picture"]:
            continue
        rising = r["call"] == RISING
        threshold = (rules.RISE_SOURCE if rising else
                     rules.LIMIT_SOURCE if r["limit_source"] == "placeholder" else None)
        out.append(Alert(
            f"{r['gene']} {r['change']} {r['call']} in plasma on "
            f"{show_date(file, r['date'])} ({_state(r)})", OBSERVED, r["rule"], threshold,
            r["date"], "weak",
            "the rising threshold is a placeholder, and near the detection limit a doubling can "
            "be sampling noise" if rising else
            "a first detection near the detection limit can be sampling noise; one draw",
            2, ("ctdna", r["entry_id"]), f"ctdna:{r['gene']}:{r['change']}:{r['call']}"))
    for t in triggers(file):
        if t["entry_id"] != last.id or not t["applies"]:
            continue
        out.append(Alert(
            t["what"] + "; for clinician review", HYPOTHESIS,
            "a call that matches what a published trial studied (ctDNA trigger rows for this "
            "cancer)", Source(LITERATURE, "; ".join(t["sources"])), t["date"], "moderate",
            "the trials studied this situation; this record may differ from them (see the "
            "comparison on the ctDNA page)", 2, ("ctdna", t["entry_id"]),
            f"ctdna:trigger:{t['gene']}"))
    return out


def summary(file: PatientFile) -> dict:
    samples = draws(file)
    if not samples:
        return {"headline": "No plasma (ctDNA) sample", "lines": [], "count": 0}
    last = samples[-1]
    here = [r for r in series(file) if r["entry_id"] == last.id
            and r["call"] not in (NOT_ON_ASSAY, NOT_STATED)]
    hit = sum(r["detected"] for r in here)
    return {"headline": f"{count(len(samples), 'plasma draw', 'plasma draws')}, latest "
                        f"{show_date(file, last.date)}: {hit} of {len(here)} covered variants "
                        "detected",
            "lines": [f"{r['gene']} {r['change']}: {r['call']} ({_state(r)})" for r in here],
            "count": len(samples)}


def methods() -> list[dict]:
    out = [
        {"rule": "\"not detected\" only where the sample states it looked for the variant "
                 "(tracked, found, or its gene on the panel); otherwise \"not on the assay\" or "
                 "\"coverage not stated\"", "source": None, "status": IMPLEMENTED,
         "applies_to": "every cancer"},
        {"rule": "detected: reported at or above the detection limit; the sample's own limit "
                 "when it states one", "source": rules.LIMIT_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer, when the sample states no limit"},
        {"rule": f"rising: at least {rules.RISE_FACTOR:g}x the previous detected value",
         "source": rules.RISE_SOURCE, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": f"falling: at most {rules.FALL_FACTOR:g}x the previous detected value",
         "source": rules.FALL_SOURCE, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": f"cleared: below the limit at {rules.CLEAR_SAMPLES} consecutive covered draws "
                 "after detection", "source": rules.CLEAR_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer"},
        {"rule": f"flat: highest over lowest detected value under {rules.STABLE_RATIO:g} across "
                 f"{rules.STABLE_MIN} or more draws", "source": rules.STABLE_SOURCE,
         "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "possible clonal hematopoiesis: not in the tumor's sequencing and in "
                 + ", ".join(_ch_genes("")), "source": rules.CH_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer (not exhaustive: other genes, TP53 among them, are not "
                       "flagged)"},
        {"rule": "molecular response (ctDNA): MR50, MR90 and MR100 (clearance) on the maximum "
                 "allele fraction or the tumor fraction, side by side; no consensus definition",
         "source": rules.MR_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer as a description; the cut-offs were studied in advanced "
                       "non-small-cell lung cancer"},
    ]
    for cancer, rows in rules.TRIGGERS.items():
        out += [{"rule": f"trial trigger: {t['what']} (a hypothesis for clinician review)",
                 "source": Source(LITERATURE, "; ".join(t["sources"])), "status": IMPLEMENTED,
                 "applies_to": cancer} for t in rows]
    return out


WORKBENCH = register(Workbench(
    key="ctdna", title="ctDNA", kinds=("sequencing",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.ctdna:render"))
