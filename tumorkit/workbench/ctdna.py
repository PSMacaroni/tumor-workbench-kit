"""ctDNA: tracked variants' allele fractions across blood draws, read against the assay's
detection limit; how they moved on treatment (molecular response, not the RECIST response of the
response workbench); variants that appear for the first time; where a plasma variant may come
from (the tumor, or blood cells: clonal hematopoiesis); and, for a cancer that has them, what a
published trial studied when a variant like this one appeared.

It reads only sequencing entries whose ``sample_type`` is plasma, and only dated ones. "Not
detected" is said only where the sample states it looked for the variant (``tracked``, a found
variant, or a ``panel`` that lists the gene), states its detection limit, and, when the tracked
item gives its depth, had reads enough to exclude the variant at that limit. A variant the assay
reported with no stated limit is detected. Every call is a rule on observed allele fractions;
the rising, falling, cleared and flat thresholds are placeholders (``ctdna_rules``). Nothing here
says to change treatment. Adapted from MuFFLe++ ``workbench/ctdna.py``.
"""

from __future__ import annotations

import math
from dataclasses import replace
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
    is_date,
    show_date,
    whole,
)
from tumorkit.workbench import Workbench, register
from tumorkit.workbench import ctdna_rules as rules

DETECTED, NOT_DETECTED, NEW, REDETECTED, RISING, FALLING, STABLE, CLEARED = (
    "detected", "not detected", "new", "re-detected", "rising", "falling", "stable", "cleared")
NOT_ON_ASSAY, NOT_STATED = "not on the assay", "coverage not stated"
NOT_FOUND = "not found (no detection limit stated)"
FEW_READS = "not found: too few reads to exclude it"
BELOW_LIMIT = "detected, below the stated limit"
FLAGGED = (NEW, REDETECTED, RISING, FALLING, CLEARED)  # calls that get a pointer C1..Cn
TUMOR_MATCHED, POSSIBLE_CH, NOT_IN_TUMOR = (
    "tumor-matched", "possible clonal hematopoiesis", "not in the tumor sequencing")
NOT_COMPUTABLE = "not computable"
MOLECULAR, CHANGE = "molecular response", "change between draws"
PROGRESSION_EVENTS = ("progression", "recurrence")
LAG_RESTS_ON = "the dates of this draw, the imaging read and the marker in this one record"


def pct(x) -> str:
    """A fraction as the page writes it: 0.004 -> "0.4%"."""
    return f"{100 * x:.3g}%" if finite(x) else ""


def at_least(x: float, limit: float) -> bool:
    """``x >= limit``, with a value at the limit by rounding (0.7 / 100 against 0.007) counted
    as at it."""
    return x >= limit or math.isclose(x, limit, rel_tol=1e-9, abs_tol=1e-15)


def _pairs(items) -> list[dict]:
    """The gene-and-change objects of a details list; anything else is skipped."""
    if not isinstance(items, (list, tuple)):
        return []
    return [v for v in items if isinstance(v, dict) and isinstance(v.get("gene"), str)
            and isinstance(v.get("change"), str)]


def draws(file: PatientFile) -> list:
    """The active, dated plasma samples, oldest first (an undated one cannot be placed)."""
    return [e for e in dna.samples(file, "plasma") if e.date]


def _limit(entry) -> float | None:
    """The detection limit the sample states, or None."""
    x = entry.details.get("detection_limit")
    return x if finite(x) and 0 < x < 1 else None


def _cell(entry, gene: str, change: str) -> dict:
    """What one sample says about one variant: whether it looked (True, False, or None when it
    does not state what it looked for), whether it reported it, its allele fraction, and the
    depth the tracked item or the found variant gives."""
    d = entry.details
    found = next((v for v in _pairs(d.get("variants"))
                  if v["gene"] == gene and v["change"] == change), None)
    item = next((t for t in _pairs(d.get("tracked"))
                 if t["gene"] == gene and t["change"] == change), None)
    tracked = _pairs(d.get("tracked"))
    panel = d.get("panel")
    genes = ({g for g in panel if isinstance(g, str)} if isinstance(panel, (list, tuple))
             else set())
    if found is not None or item is not None or gene in genes:
        covered = True
    else:
        covered = False if tracked or genes else None
    vaf = found.get("vaf") if found is not None else None
    vaf = vaf if finite(vaf) and 0 <= vaf <= 1 else None
    reads = (found.get("alt"), found.get("depth")) if found is not None else (None, None)
    depth = next((x.get("depth") for x in (found, item) if x is not None
                  and whole(x.get("depth"))), None)
    return {"covered": covered, "found": found is not None, "vaf": vaf, "depth": depth,
            "interval": dna.wilson(*reads)}


def _at_limit(c: dict, limit) -> bool:
    """Reported at or above the stated limit (no stated limit, or no value: reported)."""
    return c["found"] and (limit is None or c["vaf"] is None or at_least(c["vaf"], limit))


def _variants(samples) -> list[tuple]:
    """Every (gene, change) the plasma samples track or find, in the order first named."""
    out = {}
    for e in samples:
        for v in _pairs(e.details.get("tracked")) + _pairs(e.details.get("variants")):
            out.setdefault((v["gene"], v["change"]), None)
    return list(out)


def _uninformative(c: dict, limit) -> tuple[str, str] | None:
    """(call, rule) when a covered, unreported variant cannot be called "not detected"."""
    if c["found"]:
        return None
    if limit is None:
        return NOT_FOUND, ("looked for and not reported, but the sample states no detection "
                           "limit, so it cannot be called not detected")
    if c["depth"] is not None:
        hi = dna.wilson(0, c["depth"])[1]
        if hi > limit:
            return (f"{FEW_READS} (0 of {c['depth']})",
                    f"0 of {c['depth']} reads: the 95% upper bound {pct(hi)} is above the "
                    f"detection limit of {pct(limit)} (Wilson interval)")
    return None


def _given(file: PatientFile, day: str) -> list[str]:
    """The treatments given that day, a course that names only drugs given alongside (no
    anticancer agent and nothing unread, by ``drugs.read``) marked as such."""
    out = []
    for t in drugs.on(file, day):
        listed = t.details.get("drugs")
        listed = [x for x in listed if isinstance(x, str)] if isinstance(listed, (list, tuple)) \
            else []
        read = drugs.read(" ".join([t.name, *listed]), file.cancer)
        beside = not read.get("agents") and not read.get("rest") and read.get("alongside")
        out.append(t.name + (" (given alongside)" if beside else ""))
    return out


def _call(c: dict, limit, s: dict) -> dict:
    """One draw's call for one variant, read against the state before the draw's date ``s``:
    prev (the last informative detected value), note, seen (an informative detection came
    before), below (informative draws below the limit since that detection: a detection after
    one is "re-detected"), run (the same, counted afresh after any report: the run toward
    "cleared"), earlier, between. The kit never turns a variant the assay reported into
    "not detected"."""
    out = {"detected": False, "informative": True, "ratio": None}
    odd = _uninformative(c, limit) if c["covered"] is True else None
    if c["covered"] is not True:
        call = NOT_ON_ASSAY if c["covered"] is False else NOT_STATED
        out.update(informative=False, call=call, rule=(
            "the sample lists what its assay looked for, and not this variant or its gene"
            if call == NOT_ON_ASSAY else "the sample does not state what its assay looked for, "
            "so an absence here is not a \"not detected\""))
    elif odd:
        out.update(informative=False, call=odd[0], rule=odd[1])
    elif c["found"] and not _at_limit(c, limit):
        out.update(detected=True, informative=False, call=BELOW_LIMIT,
                   rule=f"detected; reported at {pct(c['vaf'])}, below the stated limit of "
                        f"{pct(limit)}: the assay's call stands, and the value is not used for a "
                        "trend or molecular response")
    elif c["found"]:
        out["detected"] = True
        if not s["seen"]:
            out.update(call=NEW if s["earlier"] else DETECTED,
                       rule="detected after earlier informative draws below the limit"
                       if s["earlier"] else "detected at the first informative draw")
        elif s["below"]:
            out.update(call=REDETECTED,
                       rule=f"detected again after {s['below']} informative draw(s) below the "
                            "limit")
        elif s["prev"] is None or c["vaf"] is None:
            out.update(call=DETECTED, rule=f"detected; no comparable earlier value{s['note']}")
        else:
            ratio = c["vaf"] / s["prev"]
            out.update(ratio=ratio, call=RISING if ratio >= rules.RISE_FACTOR else
                       FALLING if ratio <= rules.FALL_FACTOR else STABLE,
                       rule=f"{ratio:.2g}x the previous detected value (rising at "
                            f"{rules.RISE_FACTOR:g}x or more, falling at {rules.FALL_FACTOR:g}x "
                            "or less: placeholders)")
        where = "in between" if s["seen"] else "before it"  # nothing to sit between at a first
        out["rule"] += "".join(f"; {report} {where}" for report in s["between"])
        if limit is None and c["vaf"] is not None and c["vaf"] < rules.DEFAULT_LIMIT:
            out["rule"] += (f"; reported by the assay at {pct(c['vaf'])}; below "
                            f"{pct(rules.DEFAULT_LIMIT)}, the kit's placeholder limit (the "
                            "sample states none)")
    else:
        n = s["run"] + s["seen"]
        call = CLEARED if s["seen"] and n >= rules.CLEAR_SAMPLES else NOT_DETECTED
        rule = f"below the stated detection limit of {pct(limit)}"
        if call == CLEARED:
            rule += f"; below the limit at {n} consecutive informative draws after detection"
        elif s["seen"]:
            rule += (f"; {n} of {rules.CLEAR_SAMPLES} consecutive informative draws below the "
                     "limit needed to call it cleared")
        out.update(call=call, rule=rule)
    return out


def _after(s: dict, day: str, results: list) -> None:
    """The state after one date's draws. Draws that share a date are never ordered against each
    other: with two values on one date, the next draw has no single value to compare with.
    A date whose only detections are below the stated limit ends the run toward "cleared" and
    changes nothing else: a draw below the limit before it, or in another sample of the same
    date, still makes the next informative detection "re-detected", and that detection's rule
    names every such report since the last informative detection."""
    found = [x for x in results if x["detected"]]
    counted = [x for x in found if x["informative"]]
    informative = any(x["informative"] for x in results)
    if counted:
        values = [x["vaf"] for x in counted if x["vaf"] is not None]
        s.update(seen=True, below=0, run=0, between=[],
                 prev=values[0] if len(values) == 1 else None,
                 note=f" ({len(values)} samples on {day})" if len(values) > 1 else "")
    else:
        if s["seen"] and any(x["informative"] and not x["detected"] for x in results):
            s["below"] += 1  # an informative sample of this date did not find it
            s["run"] += 1
        if found:  # reported below the stated limit: no trend, and what came before stands
            s["run"] = 0
            shown = ", ".join(pct(x["vaf"]) or "no value" for x in found)
            s["between"].append(f"reported below the stated limit on {day} ({shown})")
    s["earlier"] = s["earlier"] or informative


def series(file: PatientFile) -> list[dict]:
    """One row per variant per plasma draw, in date order: the allele fraction against the
    detection limit, the call with its rule, whether the draw informs the calls, the treatments
    given that day and the variant's origin. Pointers C1..Cn on every new, re-detected, rising,
    falling or cleared call."""
    samples = draws(file)
    where = {(o["gene"], o["change"]): o for o in origins(file)}
    days = sorted({e.date for e in samples})
    rows = []
    for gene, change in _variants(samples):
        s = {"prev": None, "note": "", "seen": False, "below": 0, "run": 0, "earlier": False,
             "between": []}
        for day in days:
            results = []
            for e in (x for x in samples if x.date == day):
                c, limit = _cell(e, gene, change), _limit(e)
                o = where.get((gene, change), {})
                results.append({
                    "entry_id": e.id, "date": e.date, "gene": gene, "change": change,
                    "vaf": c["vaf"], "interval": c["interval"], "limit": limit,
                    "limit_source": "stated in the entry" if limit is not None else "not stated",
                    **_call(c, limit, s), "therapy": _given(file, e.date),
                    "origin": o.get("origin", NOT_IN_TUMOR),
                    "in_picture": o.get("in_picture", True), "pointer": ""})
            if any(x["detected"] for x in results):  # samples of one date are read together
                for x in results:
                    if x["call"] == CLEARED:  # its rule spoke of a run this date does not have
                        x.update(call=NOT_DETECTED, rule=(
                            f"below the stated detection limit of {pct(x['limit'])}; not "
                            "called cleared: another sample of this date reports the variant"))
            _after(s, day, results)
            rows += results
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
    gene most often mutated in clonal hematopoiesis (kept out of the tumor picture); or neither
    (kept, origin unconfirmed). Also whether its allele fraction stayed flat across draws (a
    placeholder ratio). A hypothesis: only matched white-cell sequencing settles origin."""
    samples = draws(file)
    tissue = [e for e in dna.samples(file, ("tissue", "")) if not dna.is_copy_number(e)]
    ch = _ch_genes(file.cancer)
    out = []
    for gene, change in _variants(samples):
        hits = [e for e in tissue if any(v["gene"] == gene and v["change"] == change
                                         for v in _pairs(e.details.get("variants")))]
        found = [c["vaf"] for e in samples for c in (_cell(e, gene, change),)
                 if c["covered"] and _at_limit(c, _limit(e)) and c["vaf"] is not None]
        flat = (len(found) >= rules.STABLE_MIN and min(found) > 0
                and max(found) / min(found) < rules.STABLE_RATIO)
        row = {"gene": gene, "change": change, "flat": flat, "evidence": HYPOTHESIS,
               "pattern": (f"flat across {len(found)} draws ({pct(min(found))} to "
                           f"{pct(max(found))}; ratio under {rules.STABLE_RATIO:g}, a "
                           "placeholder)" if flat else "")}
        if hits:
            when = ", ".join(show_date(file, e.date) + ("" if dna.sample_type(e) else
                                                        " (sample type not stated)")
                             for e in hits)
            row.update(origin=TUMOR_MATCHED, in_picture=True, source=rules.CH_SOURCE,
                       why=f"found in the tumor's sequencing ({when}); in blood, matched "
                           "white-cell sequencing would be needed to prove it tumor-derived")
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
                               "clonal hematopoiesis: kept out of the tumor picture; matched "
                               "white-cell sequencing would be needed to settle it")
            else:
                row.update(origin=NOT_IN_TUMOR, in_picture=True, source=rules.CH_SOURCE,
                           why=f"{tested}: it may have arisen after the biopsy, sit in another "
                               "lesion, or come from blood cells; kept in the tumor picture, "
                               "origin unconfirmed")
        out.append(row)
    return out


def _baseline(file: PatientFile, samples: list, on) -> tuple:
    """(the baseline draw, how it was chosen, whether a treatment is recorded at the later
    draw): the last draw on or before the start of the latest line of therapy running that day,
    as the treatment workbench draws lines (a course of drugs given alongside, such as a bone
    agent, never starts one); with no line running, the first draw. A draw on the same date as
    the later one is never its baseline: two samples on one date have no order."""
    from tumorkit.workbench import treatment  # another workbench: import on use

    running = [x for x in treatment.lines(file) if is_date(x["start"]) and x["start"] <= on.date
               and (x["end"] == treatment.NO_STOP or (is_date(x["end"]) and x["end"] >= on.date))]
    if not running:  # a course of drugs given alongside only starts no line
        first = samples[0]
        return first if first.date < on.date else None, "the first plasma draw", False
    line = max(running, key=lambda x: x["start"])
    before = [d for d in samples if d.date <= line["start"] and d.date < on.date]
    names = ", ".join(d[:40] for d in line["drugs"]) or "no drug named"
    return (before[-1] if before else None,
            f"the last draw on or before the start of {line['label']} ({names}, "
            f"{show_date(file, line['start'])})", True)


def _bands(before: float, after: float, clearance) -> dict:
    """MR50 and MR90 met or not; MR100 as given (True, False, or the reason it cannot be
    read)."""
    fall = round((before - after) / before, 9)
    met = {name: fall >= share for name, share in rules.MR_BANDS if name != "MR100"}
    met["MR100"] = clearance
    return met


def band_text(met: dict) -> str:
    words = [f"{k} {'met' if v is True else 'not met' if v is False else v}"
             for k, v in met.items()]
    return ", ".join(words) + " (no consensus definition)"


def response(file: PatientFile) -> list[dict]:
    """Molecular response (ctDNA), draw by draw: the percent change from a pre-treatment
    baseline draw in the maximum allele fraction of the tumor-picture variants informative at
    both draws, and in the tumor fraction when both draws state one, with the MR50, MR90 and
    MR100 (clearance) definitions side by side. With no treatment recorded at the later draw,
    the row is a plain change between draws with no bands. Not the RECIST response of the
    response workbench; no consensus definition exists."""
    samples = draws(file)
    by = {(r["entry_id"], r["gene"], r["change"]): r for r in series(file)}
    picture = sorted({(o["gene"], o["change"]) for o in origins(file) if o["in_picture"]})
    out = []
    for on in samples[1:]:
        base, basis, treated = _baseline(file, samples, on)
        if base is None:
            continue
        kind = MOLECULAR if treated else CHANGE
        common = {"baseline_id": base.id, "on_id": on.id, "baseline_date": base.date,
                  "on_date": on.date, "basis": basis, "kind": kind, "source": rules.MR_SOURCE}
        untreated = (f"{CHANGE}; no treatment is recorded at the later draw, so no molecular "
                     "response is read")
        pairs = [(g, c, by[base.id, g, c], by[on.id, g, c]) for g, c in picture
                 if (base.id, g, c) in by and (on.id, g, c) in by]
        both = [p for p in pairs if p[2]["informative"] and p[3]["informative"]]
        left_out = sum(1 for p in pairs if p not in both and p[2]["call"] not in (
            NOT_ON_ASSAY, NOT_STATED) and p[3]["call"] not in (NOT_ON_ASSAY, NOT_STATED))

        def level(r):
            return (None if r["vaf"] is None else r["vaf"]) if r["detected"] else 0.0

        before = [level(p[2]) for p in both]
        after = [level(p[3]) for p in both]
        row = {**common, "metric": "maximum allele fraction", "before": None, "after": None,
               "change_pct": None, "met": {}, "variants": len(both), "notes": []}
        if not both:
            row["band"] = f"{NOT_COMPUTABLE}: no tumor-picture variant informative at both draws"
        elif None in before or None in after:
            row["band"] = f"{NOT_COMPUTABLE}: a detected variant has no allele fraction"
        elif max(before) == 0:
            row["band"] = f"{NOT_COMPUTABLE}: nothing detected at the baseline draw"
        else:
            hi, lo = max(before), max(after)
            # a variant left out of the arithmetic but detected at a draw: the maximum would
            # hide it (a 0% that is not a 0%), so the change is not computable
            seen_left = [p for p in pairs if p not in both and (p[2]["detected"] or
                                                                 p[3]["detected"])]
            named = [f"{g} {c}: detected, "
                     + (f"reported at {state(r)}" if r["vaf"] is not None else
                        "no allele fraction given") + f" on {show_date(file, r['date'])}"
                     for g, c, b, a in seen_left for r in (b, a) if r["detected"]]
            if not seen_left:
                row.update(before=hi, after=lo, change_pct=100 * (lo - hi) / hi)
            other = [f"{g} {c}" for (g, c, _, _), b, a in zip(both, before, after, strict=True)
                     if (a > b if lo < hi else a < b if lo > hi else False)]
            if other:
                row["notes"].append("variants moving the other way: " + ", ".join(other))
            at_base = [a for b, a in zip(before, after, strict=True) if b > 0]
            of = len(at_base) + sum(1 for p in seen_left if p[2]["detected"])
            row["notes"].append(f"clearance of {sum(a == 0 for a in at_base)} of "
                                f"{count(of, 'covered variant', 'covered variants')} "
                                "detected at baseline")
            if left_out:
                row["notes"].append(f"{count(left_out, 'variant', 'variants')} left out: not "
                                    "informative at one of the draws")
            if seen_left:
                row["band"] = (f"{NOT_COMPUTABLE}: a variant left out of the arithmetic was "
                               f"detected ({'; '.join(named)}), so the change of the maximum "
                               "is not computable and no band is met")
            elif treated:
                clear = (lo == 0) if not left_out else f"{NOT_COMPUTABLE} (a variant left out)"
                row["met"] = _bands(hi, lo, clear)
                row["band"] = band_text(row["met"])
            else:
                row["band"] = untreated
        out.append(row)
        tf = (base.details.get("tumor_fraction"), on.details.get("tumor_fraction"))
        if all(finite(x) and 0 <= x <= 1 for x in tf):
            row = {**common, "metric": "tumor fraction", "before": tf[0], "after": tf[1],
                   "change_pct": None, "met": {}, "variants": None, "notes": []}
            if tf[0] == 0:
                row["band"] = (f"{NOT_COMPUTABLE}: the assay estimated no tumor fraction at "
                               "baseline")
            elif tf[1] == 0:
                row["band"] = ("none estimated at the later draw: MR50, MR90 and MR100 "
                               f"{NOT_COMPUTABLE} (the assay estimated none)" if treated else
                               f"none estimated at the later draw; {untreated}")
            else:
                row["change_pct"] = 100 * (tf[1] - tf[0]) / tf[0]
                if treated:
                    row["met"] = _bands(tf[0], tf[1], "not applicable to a tumor fraction")
                    row["band"] = band_text(row["met"])
                else:
                    row["band"] = untreated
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


def _classes(file: PatientFile, given) -> set:
    out = set()
    for g in given:
        listed = g.details.get("drugs")
        listed = [x for x in listed if isinstance(x, str)] if isinstance(listed, (list, tuple)) \
            else []
        out |= drugs.classes(" ".join([g.name, *listed]), file.cancer)
    return out


def triggers(file: PatientFile) -> list[dict]:
    """Each call that matches a trial trigger of this file's cancer (``ctdna_rules.TRIGGERS``),
    with what matched and what did not, and what the trial studied beside what this record shows.
    ``applies`` only when the drug class, the class given with it and the stated intent all
    match. A hypothesis for clinician review: it never says to change treatment. Another cancer
    has none."""
    out = []
    rows = series(file)
    for t in rules.TRIGGERS.get(file.cancer, ()):
        for r in rows:
            if r["gene"] != t["gene"] or r["call"] not in t["calls"]:
                continue
            given = drugs.on(file, r["date"])
            names = _given(file, r["date"])
            classes = _classes(file, given)
            full = sorted({" ".join(g.details["intent"].split()) for g in given
                           if isinstance(g.details.get("intent"), str)
                           and g.details["intent"].strip()})
            intents = [_shown_intent(i, t["not_intent"]) for i in full]
            class_match = t["under_class"] in classes
            checks = [(t["with_class"] in classes,
                       f"a {t['with_class']} given with it",
                       f"no {t['with_class']} recorded with it")]
            # intent is free text: "Adjuvant", "neoadjuvant", "adjuvant endocrine" all exclude
            bad = [_shown_intent(i, t["not_intent"]) for i in full
                   if any(w in i.lower() for w in t["not_intent"])]
            checks.append((not bad, "stated intent " + ", ".join(intents) if intents else
                           "intent not stated (not excluded)", f"stated intent {', '.join(bad)}"))
            applies = class_match and all(ok for ok, _, _ in checks)
            when = show_date(file, r["date"])
            head = f"{r['gene']} {r['change']} {r['call']} on {when}"
            if not class_match:
                what = (f"{head}, not on an {t['under_class']}: the situation the trials studied "
                        "does not apply")
            else:
                matched = "; ".join(m for ok, m, _ in checks if ok)
                missed = "; ".join(m for ok, _, m in checks if not ok)
                what = (f"{head} while on {', '.join(names)}: matches the trials' drug class (an "
                        f"{t['under_class']}); {t['situation']}"
                        + (f"; also matched: {matched}" if matched else "")
                        + (f"; not matched: {missed}" if missed else ""))
            prior = [p for p in _progressions(file) if p[0] <= r["date"]]
            later = by_date(e for e in file.active if e.kind == "treatment" and e.date
                            and e.date > r["date"])
            earlier = [e for e in draws(file) if e.date < r["date"]]
            limit = (f"detection limit {pct(r['limit'])}" if r["limit"] is not None else
                     "no detection limit stated")
            record = {
                "on": ", ".join(names) or "no treatment recorded that day",
                "intent": ", ".join(intents) or "intent not stated",
                "progression": (f"{prior[-1][1]} on {show_date(file, prior[-1][0])}" if prior
                                else "no progression recorded at or before this draw"),
                "monitoring": (count(len(earlier), "earlier plasma draw", "earlier plasma draws")
                               + f"; {limit}"),
                "next": (f"{show_date(file, later[0].date)}: {later[0].name}" if later else
                         "no later treatment recorded")}
            out.append({
                "pointer": r["pointer"], "gene": r["gene"], "change": r["change"],
                "date": r["date"], "entry_id": r["entry_id"], "call": r["call"],
                "vaf": r["vaf"], "on": names, "class_match": class_match, "applies": applies,
                "what": what,
                "compare": [(aspect, studied, record[k]) for aspect, studied, k in t["studied"]],
                "sources": list(t["sources"]), "evidence": HYPOTHESIS,
                "use": "evidence for clinician review"})
    return out


def low_shedding(file: PatientFile) -> list[dict]:
    """Draws in which no tumor-matched variant the assay looked for was detected, read only where
    a "not detected" could be said: there, the absence of every other variant says little (low
    tumor shedding gives false negatives). A draw with a detection below the stated limit is not
    one of them."""
    return [s for s in _shedding(file) if s["read"]]


def shedding_unread(file: PatientFile) -> list[dict]:
    """Draws that looked for a tumor-matched variant, detected none, and could not say "not
    detected" for any (no stated limit, or too few reads): low shedding cannot be read there."""
    return [s for s in _shedding(file) if not s["read"]]


def _shedding(file: PatientFile) -> list[dict]:
    matched = {(o["gene"], o["change"]) for o in origins(file) if o["origin"] == TUMOR_MATCHED}
    out = []
    rows = series(file)
    for e in draws(file):
        looked = [r for r in rows if r["entry_id"] == e.id and (r["gene"], r["change"]) in matched
                  and r["call"] not in (NOT_ON_ASSAY, NOT_STATED)]
        if not looked or any(r["detected"] for r in looked):
            continue
        here = [r for r in looked if r["informative"]]
        names = ", ".join(f"{r['gene']} {r['change']}" for r in (here or looked))
        out.append({"entry_id": e.id, "date": e.date, "evidence": OBSERVED, "read": bool(here),
                    "what": (f"{show_date(file, e.date)}: no tumor-matched variant detected "
                             f"({names}): a \"not detected\" here may be low shedding, not "
                             "absence") if here else
                            (f"{show_date(file, e.date)}: {names} "
                             + "; ".join(sorted({r['call'] for r in looked}))
                             + ": \"not detected\" cannot be said there")})
    return out


def _marker_key(name) -> str:
    return "".join(ch for ch in name.lower() if ch.isalnum()) if isinstance(name, str) else ""


def lead_lag(file: PatientFile) -> list[dict]:
    """Each new or rising call against the next stated progression and the next value of the
    cancer's tumor marker above its reference limit, in days. The dates are observed; setting
    them side by side is a reading of this one record (a hypothesis), not a validated lead
    time."""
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
        bits = [f"{_gap(r['date'], prog[0])} the {prog[1]} on {show_date(file, prog[0])}"
                ] if prog else []
        if mark:
            bits.append(f"{_gap(r['date'], mark[0])} {mark[1]} {mark[2]:g} above its "
                        f"reference limit on {show_date(file, mark[0])}")
        out.append({
            "pointer": r["pointer"], "gene": r["gene"], "change": r["change"],
            "date": r["date"], "call": r["call"], "progression_date": prog[0] if prog else None,
            "marker_date": mark[0] if mark else None, "evidence": HYPOTHESIS,
            "rests_on": LAG_RESTS_ON,
            "what": f"{r['gene']} {r['change']} {r['call']} on {show_date(file, r['date'])} came "
                    + (" and ".join(bits) if bits else "with no later stated progression and no "
                       "later tumor marker above its limit in the record"),
            "caveat": "an observed order of events in this record, not a validated lead time"})
    return out


def _gap(a: str, b: str) -> str:
    days = (date.fromisoformat(b) - date.fromisoformat(a)).days
    return "on the same day as" if days == 0 else f"{count(days, 'day', 'days')} before"


# --- the workbench contract ---------------------------------------------------------------------


def _latest(rows: list[dict]) -> dict:
    """(gene, change) -> its last row from a draw that looked for it (else its last row)."""
    out: dict = {}

    def looked(r):
        return r["call"] not in (NOT_ON_ASSAY, NOT_STATED)

    for r in rows:
        k = (r["gene"], r["change"])
        if looked(r) or k not in out or not looked(out[k]):
            out[k] = r
    return out


def state(r: dict) -> str:
    """A row's value as words: the allele fraction, the call that says nothing could be read,
    or "not detected" against its stated limit."""
    if r["call"] == BELOW_LIMIT:
        return (f"{pct(r['vaf']) or 'no allele fraction given'}, below the stated limit of "
                f"{pct(r['limit'])}")
    if r["detected"]:
        return pct(r["vaf"]) or "detected, no allele fraction given"
    if not r["informative"]:
        return r["call"]
    return f"not detected (<{pct(r['limit'])})"


def _shown_intent(intent: str, excluding) -> str:
    """A stated intent as shown: 40 characters, and the word that excluded it when the cut
    hides that word (the match itself reads the full text)."""
    cut = intent[:40].rstrip() + ("…" if len(intent) > 40 else "")
    word = next((t.strip(".,;:()") for t in intent.split()  # the record's own word, whole:
                 if any(w in t.lower() for w in excluding)), None)  # neoadjuvant, not adjuvant
    return cut + (f" (…{word}…)" if word and word.lower() not in cut.lower() else "")


def _beside(r: dict) -> str:
    """A row's value in brackets, to follow its call in a sentence without saying the call
    twice ("not detected (<0.1%)", never "not detected (not detected (<0.1%))"); "" when the
    value is the call."""
    if r["call"] == BELOW_LIMIT:  # the call already says below the stated limit
        return f" ({pct(r['vaf']) or 'no allele fraction given'}; the limit is {pct(r['limit'])})"
    rest = state(r).removeprefix(r["call"]).strip(" ,;:")
    rest = rest[1:-1] if rest.startswith("(") and rest.endswith(")") else rest
    return f" ({rest})" if rest else ""


def findings(file: PatientFile) -> list[Finding]:
    rows = series(file)
    out = []
    for (gene, change), r in _latest(rows).items():
        mine = [x for x in rows if x["gene"] == gene and x["change"] == change]
        informative = [x for x in mine if x["informative"]]
        hit = sum(x["detected"] for x in informative)
        low = sum(x["call"] == BELOW_LIMIT for x in mine)
        detail = ({"value": r["vaf"]} if r["detected"] and r["informative"]
                  and r["vaf"] is not None else {})
        if detail and r["interval"]:
            detail["uncertainty"] = list(r["interval"])
        out.append(Finding(
            f"ctdna:{gene}:{change}",
            f"{gene} {change} in plasma: {r['call']} on {show_date(file, r['date'])}"
            f"{_beside(r)}; detected in {hit} of "
            f"{count(len(informative), 'informative draw', 'informative draws')}"
            + (f"; reported below the stated limit in {count(low, 'draw', 'draws')}" if low
               else "") + ".",
            OBSERVED, "ctdna", tuple(x["entry_id"] for x in mine), detail))
    for o in origins(file):
        mine = [r for r in rows if (r["gene"], r["change"]) == (o["gene"], o["change"])]
        if o["origin"] == POSSIBLE_CH and any(r["detected"] for r in mine):
            out.append(Finding(
                f"ctdna:ch:{o['gene']}:{o['change']}",
                f"{o['gene']} {o['change']}: {POSSIBLE_CH} ({o['why']})"
                + (f"; {o['pattern']}" if o["pattern"] else "") + ".",
                HYPOTHESIS, "ctdna", (), {}))
    out += [Finding(f"ctdna:shedding:{s['entry_id']}", s["what"] + ".", OBSERVED, "ctdna",
                    (s["entry_id"],), {}) for s in low_shedding(file)]
    for m in response(file):
        numbers = m["band"] if m["before"] is None else (
            f"{pct(m['before'])} to "
            + ("none estimated" if m["metric"] == "tumor fraction" and m["after"] == 0
               else pct(m["after"]))
            + ("" if m["change_pct"] is None else f" ({m['change_pct']:+.0f}%)")
            + f"; {m['band']}")
        notes = "".join(f"; {n}" for n in m["notes"])
        title = "Molecular response" if m["kind"] == MOLECULAR else "Change between draws"
        out.append(Finding(
            f"ctdna:mr:{m['metric'].replace(' ', '-')}:{m['on_id']}",
            f"{title}, {m['metric']}, from {show_date(file, m['baseline_date'])} to "
            f"{show_date(file, m['on_date'])}: {numbers}{notes}.", OBSERVED, "ctdna",
            (m["baseline_id"], m["on_id"]),
            {"value": round(m["change_pct"], 1)} if m["change_pct"] is not None else {}))
    out += [Finding(f"ctdna:trigger:{t['gene']}:{t['change']}:{t['entry_id']}",
                    f"{t['what']}; for clinician review.", HYPOTHESIS, "ctdna", (t["entry_id"],),
                    {}) for t in triggers(file)]
    return out


def latest(file: PatientFile) -> list:
    """Every plasma draw on the latest date (two samples on one date are both the latest)."""
    samples = draws(file)
    return [e for e in samples if e.date == samples[-1].date] if samples else []


def _unique(out: list[Alert]) -> list[Alert]:
    """Alert keys made unique: a repeat (one variant in two samples of one date) gets its entry
    id."""
    seen: set = set()
    keyed = []
    for a in out:
        key = a.key if a.key not in seen else f"{a.key}:{a.opens[1]}"
        seen.add(key)
        keyed.append(replace(a, key=key))
    return keyed


def alerts(file: PatientFile) -> list[Alert]:
    """On the latest date only: one alert per variant for a new or rising call (two samples on
    that date give one alert that names the other sample's reading when it differs), and one per
    variant for a trial trigger whose situation applies."""
    last = {e.id for e in latest(file)}
    today = [r for r in series(file) if r["entry_id"] in last]
    out, done = [], set()
    for r in today:
        pair = (r["gene"], r["change"])
        if r["call"] not in (NEW, RISING) or not r["in_picture"] or pair in done:
            continue
        done.add(pair)
        others = [x for x in today if (x["gene"], x["change"]) == pair and x is not r]
        differ = [f"{x['call']}{_beside(x)}" for x in others
                  if (x["call"], state(x)) != (r["call"], state(r))]
        rising = r["call"] == RISING
        out.append(Alert(
            f"{r['gene']} {r['change']} {r['call']} in plasma on "
            f"{show_date(file, r['date'])}{_beside(r)}"
            + (f"; in the other sample of that date: {differ[0]}" if differ and len(others) == 1
               else f"; in {len(differ)} of the {len(others)} other samples of that date: "
               f"{', '.join(differ)}" if differ else
               f"; the same in the {count(len(others), 'other sample', 'other samples')} of "
               "that date" if others else ""), OBSERVED, r["rule"],
            rules.RISE_SOURCE if rising else None, r["date"], "weak",
            "the rising threshold is a placeholder, and near the detection limit a doubling can "
            "be sampling noise" if rising else
            "a first detection near the detection limit can be sampling noise; one draw",
            2, ("ctdna", r["entry_id"]), f"ctdna:{r['gene']}:{r['change']}:{r['call']}"))
    hits = [t for t in triggers(file) if t["entry_id"] in last and t["applies"]]
    fired = set()
    for t in hits:
        if (t["gene"], t["change"]) in fired:
            continue
        fired.add((t["gene"], t["change"]))
        n = sum((x["gene"], x["change"]) == (t["gene"], t["change"]) for x in hits)
        out.append(Alert(
            t["what"] + (f" (in {n} samples of that date)" if n > 1 else "")
            + "; for clinician review", HYPOTHESIS,
            "a call that matches what a published trial studied: the drug class, the class "
            "given with it and the stated intent (ctDNA trigger rows for this cancer)",
            Source(LITERATURE, "; ".join(t["sources"])), t["date"], "moderate",
            "the trials studied this situation; this record may differ from them (see the "
            "comparison on the ctDNA page)", 2, ("ctdna", t["entry_id"]),
            f"ctdna:trigger:{t['gene']}:{t['change']}"))
    return _unique(out)


def summary(file: PatientFile) -> dict:
    samples, last = draws(file), latest(file)
    if not samples:
        return {"headline": "No plasma (ctDNA) sample", "lines": [], "count": 0}
    ids = {e.id for e in last}
    here = [r for r in series(file) if r["entry_id"] in ids
            and r["call"] not in (NOT_ON_ASSAY, NOT_STATED)]
    hit = sum(r["detected"] for r in here)
    two = f" ({count(len(last), 'sample', 'samples')})" if len(last) > 1 else ""
    return {"headline": f"{count(len(samples), 'plasma draw', 'plasma draws')}, latest "
                        f"{show_date(file, last[0].date)}{two}: {hit} of {len(here)} covered "
                        + ("variant results detected" if two else "variants detected"),
            "lines": [f"{r['gene']} {r['change']}: {r['call']}{_beside(r)}" for r in here],
            "count": len(samples)}


def methods() -> list[dict]:
    out = [
        {"rule": "\"not detected\" only where the sample states it looked for the variant "
                 "(tracked, found, or its gene on the panel) and states its detection limit; "
                 "otherwise \"not on the assay\", \"coverage not stated\" or \"not found (no "
                 "detection limit stated)\", which count toward no call", "source": None,
         "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "\"not detected\" needs reads enough: 0 variant reads of the tracked depth whose "
                 "95% upper bound is above the limit is \"not found: too few reads\"",
         "source": rules.READS_SOURCE, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "a variant the assay reported with no stated limit is detected; a value below "
                 "0.1% is qualified against the kit's placeholder limit, never turned into "
                 "\"not detected\"", "source": rules.LIMIT_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer"},
        {"rule": "a variant the assay reported below the sample's stated limit stays detected "
                 "(\"detected, below the stated limit\"): no clearance, no MR100, no low "
                 "shedding; its value enters no trend, band or alert, and the next informative "
                 "detection keeps its own call", "source": None, "status": IMPLEMENTED,
         "applies_to": "every cancer"},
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
                 "allele fraction or the tumor fraction from a pre-treatment draw, side by side; "
                 "no consensus definition; with no treatment recorded, only the change between "
                 "draws", "source": rules.MR_SOURCE, "status": IMPLEMENTED,
         "applies_to": "every cancer as a description; the cut-offs were studied in advanced "
                       "non-small-cell lung cancer"},
    ]
    for cancer, rows in rules.TRIGGERS.items():
        out += [{"rule": f"trial trigger: {t['what']}, alerted only when given with a "
                         f"{t['with_class']} and not with a stated intent of "
                         f"{', '.join(t['not_intent'])} (a hypothesis for clinician review)",
                 "source": Source(LITERATURE, "; ".join(t["sources"])), "status": IMPLEMENTED,
                 "applies_to": cancer} for t in rows]
    return out


WORKBENCH = register(Workbench(
    key="ctdna", title="ctDNA", kinds=("sequencing",), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.ctdna:render"))
