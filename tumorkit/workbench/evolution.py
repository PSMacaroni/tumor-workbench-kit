"""Evolution: the record read as a history of the tumor. Which routes of resistance a cited table
describes for the drug classes this patient has had (hypotheses), the order of a sample's
mutations from their allele fractions and how a variant's share of cells moves across samples
(model inferences), and the general rules the view applies.

A hypothesis says what its source observed, in whom, and what in this record it rests on, for
clinician review: never a drug to give or a test to order. The table is data keyed by the
cancer (``evolution_table.TABLE``); a file of a cancer with no table gets no hypothesis and says
why. An alert is raised only for a row whose change is observed in the file, on or after a
recorded drug of the row's class, when no other page already alerts on that observation.

Clonal order and the cancer cell fraction are computed only when the sample states its purity
and the file gives the gene's copies (copies are never derived from a log2 ratio); otherwise the
result says what is missing. Adapted from MuFFLe++ ``evolution.py`` (MIT): ``context``,
``_documented``, ``_receptor_status``, ``hypothesis_set``, ``_present``, ``_applies``,
``clonal``, ``clonal_panel``.
"""

from __future__ import annotations

import re

from tumorkit import dna, drugs
from tumorkit.model import (
    HYPOTHESIS,
    IMPLEMENTED,
    INFERENCE,
    LITERATURE,
    OBSERVED,
    Alert,
    Finding,
    PatientFile,
    Source,
    count,
    finite,
    is_date,
    show_date,
    whole,
)
from tumorkit.workbench import Workbench, register
from tumorkit.workbench import evolution_table as table

WORDS = {True: "positive", False: "negative", None: "not settled"}
BEFORE, AFTER = ("before the first new site recorded on imaging",
                 "on or after the first new site recorded on imaging")
NO_SITE, NO_START = "no new site recorded on imaging", "no start date recorded"
PLASMA = "a plasma sample (cell-free DNA, not a share of tumor cells)"
PAIR_LIMIT = 30  # ponytail: pairs among the 30 highest only; a full matrix of 5,000 is 12.5M
ORDER_RULE = ("Ordered by how much of the row's context this file shows (a recorded treatment of "
              "the row's class counts most, then an observed change in its genes, then the "
              "receptor status), then by the latest matching treatment, then by the strength of "
              "the evidence: a fixed ordering rule, not a probability.")
ASSUMPTIONS = ("each mutation on one copy of its gene; the gene's total copy number holds at the "
               "variant; normal cells diploid; 95% Wilson intervals from the read counts; one "
               "sample is one place at one time")
NESTING = Source(LITERATURE, "95% Wilson score interval (Wilson EB, J Am Stat Assoc "
                             "1927;22:209-212); cell fraction by the ABSOLUTE relation (Carter et "
                             "al. Nat Biotechnol 2012;30:413-421); two lower bounds summing past "
                             "1 must share cells (the pigeonhole rule, as in MuFFLe++ "
                             "evolution.clonal)")


def _d(entry) -> dict:
    d = getattr(entry, "details", None)
    return d if isinstance(d, dict) else {}


def _when(file: PatientFile, day) -> str:
    return show_date(file, day) if is_date(day) else "no date"


# --------------------------------------------------------------------------- context

def _word(value) -> bool | None:
    """A stated status as True (positive) or False (negative); anything else None. The first word
    decides ("positive (95%)"); a percent, a score or "equivocal" is never turned into a status."""
    if not isinstance(value, str):
        return None
    m = re.match(r"\s*(positive|negative)\b", value, re.I)
    return None if m is None else m.group(1).lower() == "positive"


def _statements(file: PatientFile, members: set) -> dict:
    """source label -> {marker: set of stated statuses}: the profile's biomarkers, then each
    document's receptor facts (from the documents workbench, read there, not here)."""
    from tumorkit.workbench import documents  # another workbench: imported when needed

    out: dict[str, dict] = {}
    markers = file.profile.get("biomarkers")
    for name, value in (markers.items() if isinstance(markers, dict) else ()):
        key = name.strip().upper() if isinstance(name, str) else ""
        if key in members and _word(value) is not None:
            out.setdefault("the profile", {}).setdefault(key, set()).add(_word(value))
    for f in documents.facts(file):
        key = (f["field"] or f["name"]).strip().upper()
        if key in members and _word(f["value"]) is not None:
            where = f"document {f['entry_id']} ({_when(file, f['date'])})"
            out.setdefault(where, {}).setdefault(key, set()).add(_word(f["value"]))
    return out


def _group_states(said: dict, members: tuple) -> set:
    """What one source states for a group: positive when any member is stated positive, negative
    when every member is stated negative; both when the source states both, or states one member
    both ways (one report with two values settles nothing)."""
    if any(len(said.get(m, ())) > 1 for m in members):
        return {True, False}
    states = set()
    if any(True in said.get(m, ()) for m in members):
        states.add(True)
    if all(False in said.get(m, ()) for m in members):
        states.add(False)
    return states


def _said(said: dict, members: tuple) -> str:
    return ", ".join(f"{m} {' and '.join(WORDS[s] for s in sorted(said[m], reverse=True))}"
                     for m in members if m in said)


def receptor_status(file: PatientFile) -> tuple[dict, dict, list[str]]:
    """(group -> True, False or None; group -> where it comes from; notes). A status is kept
    only when every source that settles it agrees: when one report states two values, or two
    sources disagree, the status is None and the note names each statement (none is picked)."""
    groups = table.RECEPTOR_GROUPS.get(file.cancer, {})
    members = {m for ms in groups.values() for m in ms}
    by_source = _statements(file, members) if groups else {}
    status, origin, notes = {}, {}, []
    for g, ms in groups.items():
        label = table.GROUP_NAMES.get(g, g)
        stated = {src: s for src, s in by_source.items() if any(m in s for m in ms)}
        settled = {src: _group_states(s, ms) for src, s in stated.items()}
        settled = {src: st for src, st in settled.items() if st}
        union = {x for st in settled.values() for x in st}
        words = "; ".join(f"{src} states {_said(s, ms)}" for src, s in stated.items())
        if len(union) == 1:
            status[g] = next(iter(union))
            origin[g] = "stated in " + ", ".join(settled)
        elif union:
            status[g], origin[g] = None, "conflicting statements in " + ", ".join(settled)
            notes.append(f"{label[0].upper()}{label[1:]} status: {words}. The statements "
                         "disagree, so none is picked; rows that need it are conditional.")
        else:
            status[g], origin[g] = None, "not stated" if not stated else "not settled"
            if stated:
                notes.append(f"{label[0].upper()}{label[1:]} status: {words}, which settles "
                             "neither (positive needs any of " + ", ".join(ms) + " positive, "
                             "negative needs all of them negative).")
    return status, origin, notes


def _observations(file: PatientFile) -> dict:
    """gene -> the changes the file's sequencing entries report, each with its entry, date and
    sample type, in date order (plasma included: a found variant is observed)."""
    from tumorkit.workbench import genome

    out: dict[str, list] = {}
    for e in dna.samples(file):
        for v in genome.good_variants(e):
            out.setdefault(v["gene"], []).append({
                "gene": v["gene"], "change": v["change"], "entry_id": e.id, "date": e.date,
                "sample": genome.sample_name(e), "sample_type": dna.sample_type(e)})
    return out


def _copy_number(file: PatientFile) -> dict:
    """gene -> the copy-number calls the file itself states, or 0 copies (observed; a rule's call
    from copies and ploidy is an inference and not counted as seeing an event)."""
    from tumorkit.workbench import genome

    out: dict[str, list] = {}
    for e in dna.samples(file):
        for r in genome.landscape(e):
            if r["evidence"] == OBSERVED and r["call"] is not None:
                out.setdefault(r["gene"], []).append({
                    "gene": r["gene"], "change": r["call_text"], "call": r["call"],
                    "entry_id": e.id, "date": e.date, "sample": genome.sample_name(e),
                    "sample_type": dna.sample_type(e), "copy_number": True})
    return out


def _first_site(file: PatientFile) -> dict | None:
    """The first dated imaging read that records a new site."""
    for e in sorted((x for x in file.active if x.kind == "imaging" and is_date(x.date)),
                    key=lambda x: x.date):
        read = _d(e).get("read")
        sites = read.get("new_sites") if isinstance(read, dict) else None
        sites = [str(s)[:40] for s in sites if isinstance(s, str) and s.strip()] \
            if isinstance(sites, (list, tuple)) else []
        if sites:
            return {"date": e.date, "entry_id": e.id, "sites": sites}
    return None


def _treatments(file: PatientFile, first: dict | None) -> list[dict]:
    """The file's courses as the treatment workbench reads them, with each drug's classes."""
    from tumorkit.workbench import treatment

    out = []
    for c in treatment.courses(file):
        classes = sorted({k for name in c["drugs"] for k in drugs.classes(name, file.cancer)})
        start = c["start"]
        setting = (NO_START if start is None else NO_SITE if first is None
                   else BEFORE if start < first["date"] else AFTER)
        out.append({"entry_id": c["id"], "name": c["name"], "agents": c["drugs"],
                    "classes": classes, "date": start,
                    "end_date": c["end"] if is_date(c["end"]) else None,
                    "intent": c["intent"], "setting": setting})
    return out


def context(file: PatientFile) -> dict:
    """What the file says, all observed: receptor status by group with where it comes from and
    every disagreement, the observed changes by gene, the copy-number calls the file states, the
    treatments with their drugs, classes and setting, and the first new site on imaging."""
    receptors, receptor_from, receptor_notes = receptor_status(file)
    first = _first_site(file)
    return {"receptors": receptors, "receptor_from": receptor_from,
            "receptor_notes": receptor_notes, "drivers": _observations(file),
            "copy_number": _copy_number(file), "treatments": _treatments(file, first),
            "first_metastasis": first}


# --------------------------------------------------------------------------- hypotheses

def _subtype(want: dict, receptors: dict) -> str:
    """"none required", "met", "not met" or "unknown" (a status the file does not settle)."""
    if not want:
        return "none required"
    states = {k: receptors.get(k) for k in want}
    if any(s is not None and s != want[k] for k, s in states.items()):
        return "not met"
    return "met" if all(s is not None for s in states.values()) else "unknown"


def _wanted(want: dict) -> str:
    return ", ".join(f"{table.GROUP_NAMES.get(k, k)} {'positive' if v else 'negative'}"
                     for k, v in want.items())


def _seen(row: dict, ctx: dict) -> list[dict]:
    """The observations that count as the row's event: changes matching ``observed_as`` ("" any
    change of its genes, None never) and copy-number calls in ``cn``."""
    pattern = row.get("observed_as")
    out = []
    if pattern is not None:
        for g in row["genes"]:
            out += [o for o in ctx["drivers"].get(g, ())
                    if re.search(pattern, f"{o['gene']} {o['change']}")]
    for g, calls in row.get("cn", {}).items():
        out += [o for o in ctx["copy_number"].get(g, ()) if o["call"] in calls]
    return out


def _applies(against: dict, under: list[dict]) -> bool | None:
    """Whether a setting-specific caveat applies here: an "adjuvant" caveat applies when every
    matching course began before the first new site on imaging or states an adjuvant intent."""
    if against.get("applies") != "adjuvant":
        return None
    return bool(under) and all(t["setting"] == BEFORE or re.search(r"\badjuvant\b", t["intent"],
                                                                     re.I) for t in under)


def _obs_text(file: PatientFile, o: dict) -> str:
    kind = f", {o['sample_type']}" if o["sample_type"] else ""
    return (f"{o['gene']} {o['change']} in sample {o['sample'][:40]}{kind} "
            f"({_when(file, o['date'])})")


def _acquired(seen: list[dict], under: list[dict]) -> list[dict]:
    """The first observation of each change whose first dated observation is on or after the
    start of a matching course: a change seen before the drug was given is not acquired under
    it."""
    first: dict[tuple, dict] = {}
    for o in sorted((o for o in seen if is_date(o["date"])), key=lambda o: o["date"]):
        first.setdefault((o["gene"], o["change"]), o)
    return [o for o in first.values()
            if any(t["date"] and o["date"] >= t["date"] for t in under)]


def _civic(file: PatientFile, row: dict) -> list[dict]:
    """The saved CIViC items about the row's genes whose profile matches the row's event."""
    from tumorkit.workbench import genome

    if not row.get("civic"):
        return []
    out = []
    for g in row["genes"]:
        for i in genome.civic_items(file, g):
            profile = i.get("profile") if isinstance(i.get("profile"), str) else ""
            if not profile or re.search(row["civic"], profile):
                out.append({"entry_id": i["entry_id"], "ref": str(i.get("ref", ""))[:20],
                            "level": str(i.get("level", ""))[:5], "profile": profile[:40],
                            "significance": str(i.get("significance", ""))[:40],
                            "url": i.get("url") if isinstance(i.get("url"), str) else ""})
    return out


def _watch(file: PatientFile, row: dict) -> list[str]:
    """The sequencing watch-list rows that are this row's change under the same drug class."""
    from tumorkit.workbench.sequencing_data import WATCH

    if row.get("observed_as") is None:
        return []
    return [w["source"] for w in WATCH.get(file.cancer, ())
            if w.get("gene") in row["genes"] and w.get("under_class") in row["under"]]


def hypotheses(file: PatientFile) -> dict:
    """The table rows this file raises, ranked by a fixed rule, each labeled hypothesis with what
    its sources report, what would count as seeing it in the record, and what in this record it
    rests on; the rows not raised with the reason. A file of a cancer with no table gets none."""
    rows = table.TABLE.get(file.cancer)
    base = {"rule": ORDER_RULE, "evidence": HYPOTHESIS,
            "use": "what the cited sources observed, for clinician review; never advice"}
    if not rows:
        return base | {"items": [], "not_raised": [], "context": None, "notes": [
            f"The table of resistance routes holds rows for {', '.join(table.TABLE)} cancer "
            f"only, each from sources about that cancer; this file is {file.cancer[:40]} cancer, "
            "so no row is raised."]}
    ctx = context(file)
    rec, src, rx = ctx["receptors"], ctx["receptor_from"], ctx["treatments"]
    notes = [] if rx else ["No treatment recorded; no row is raised by a drug class."]
    notes += ctx["receptor_notes"]
    if None in rec.values():
        notes.append("Receptor status in this file: " + ", ".join(
            f"{table.GROUP_NAMES[k]} {WORDS[v]} ({src[k]})" for k, v in rec.items())
            + "; rows that need it are shown as conditional.")
    ranked, skipped = [], []
    for n, row in enumerate(rows):
        sub = _subtype(row["subtype"], rec)
        under = [t for t in rx if set(t["classes"]) & set(row["under"])]
        need = [g for g in row["needs"] if g in ctx["drivers"]]
        seen = _seen(row, ctx)
        reason = None
        if sub == "not met":
            reason = (f"needs {_wanted(row['subtype'])}; this file: " + ", ".join(
                f"{table.GROUP_NAMES[k]} {WORDS[rec[k]]} ({src[k]})" for k in row["subtype"]))
        elif row["needs"] and not need:
            reason = f"needs an observed {' or '.join(row['needs'])} change; none in this file"
        elif row["under"] and not under and not seen:
            reason = (f"needs a recorded {' or '.join(row['under'])}; "
                      + ("no treatment recorded, and none is assumed" if not rx else
                         "no course of this file is one"))
        if reason:
            skipped.append({"id": row["id"], "event": row["event"], "reason": reason})
            continue
        why = [f"{', '.join(t['agents'][:4]) or t['name'][:40]} "
               f"({', '.join(c for c in t['classes'] if c in row['under'])}) recorded from "
               f"{_when(file, t['date'])}, {t['setting']}" for t in under]
        why += [f"observed {_obs_text(file, o)}" for g in dict.fromkeys(need)
                for o in ctx["drivers"][g][:1] if o not in seen]
        why += [f"observed {_obs_text(file, o)}" for o in seen[:5]]
        why += [f"{_wanted({k: want})}: {src[k]}" if rec.get(k) is not None else
                f"applies if {_wanted({k: want})}: {src.get(k) or 'not stated'}"
                for k, want in row["subtype"].items()]
        if seen:
            status = "observed: " + "; ".join(_obs_text(file, o) for o in seen[:5]) + (
                "; this table does not judge whether the exact change is the event described"
                if row["observed_as"] == "" else "")
        elif row["observed_as"] is None and not row.get("cn"):
            status = "not read from the record by this table (what would count is stated)"
        else:
            status = "not observed in this file"
        support = [{**e, "source": table.source(e["source"])} for e in row["support"]]
        against = [{**a, "source": table.source(a["source"]), "applies_here": _applies(a, under)}
                   for a in row["against"]]
        lead = next((e for e in support if e["frequency"] != table.NOT_STATED), support[0])
        score = 2 * bool(under) + bool(need or seen) + (sub == "met")
        latest = max((t["date"] for t in under if t["date"]), default="")
        ranked.append(((score, latest), (row["strength"], n), {
            "id": row["id"], "key": f"evo:{row['id']}", "event": row["event"],
            "genes": row["genes"], "evidence": HYPOTHESIS, "status": status, "seen": seen,
            "seen_after": _acquired(seen, under), "under": under,
            "classes": row["under"],
            "subtype": sub,
            "why": why or [f"applies to any {file.cancer[:40]} cancer in this table"],
            "seen_as": row["seen_as"], "found_by": row["found_by"], "setting": row["setting"],
            "support": support, "against": against,
            "frequency": f"{lead['frequency']} ({lead['source']['cite']}, {lead['cohort']})",
            "strength": table.STRENGTH[row["strength"]], "strength_rank": row["strength"],
            "civic": _civic(file, row), "watch": _watch(file, row)}))
    ranked.sort(key=lambda r: r[1])
    ranked.sort(key=lambda r: r[0], reverse=True)  # stable: ties keep strength, then table order
    return base | {"items": [r[2] for r in ranked], "not_raised": skipped, "notes": notes,
                   "context": ctx}


# --------------------------------------------------------------------------- clonal order

def _usable(v: dict) -> str:
    """Why a variant cannot enter the clonal order, or "" when it can."""
    if not isinstance(v, dict):
        return "not a variant"
    alt, depth = v.get("alt"), v.get("depth")
    if not (whole(alt) and whole(depth) and 0 < depth and alt <= depth):
        return "read counts not stated"
    copies = v.get("copies")
    if not (finite(copies) and copies >= 1):
        return "copies at the gene not stated" if copies is None else "fewer than 1 copy"
    return ""


def clonal(variants, purity=None) -> dict:
    """Clonal order of one sample's mutations, as alternatives (a model inference).

    ``variants``: [{variant, alt, depth, copies}], ``copies`` the gene's total copy number in the
    tumor. Each mutation is assumed to sit on one copy of its gene. With the sample's ``purity``
    the measure is the cancer cell fraction (``tumorkit.dna.ccf``) at the allele fraction and at
    its 95% Wilson bounds; without it, only the lower bound copies x allele fraction (whatever
    the purity, a cell fraction is at least that). Two variants whose lower bounds sum past 1
    must share cells: the higher came first and the other arose inside its lineage. Overlapping
    intervals cannot be ordered; without a purity, different copies at two genes break the
    comparison. A variant without read counts or copies is listed in ``missing``."""
    has_purity = dna.ccf(0, purity, 1) is not None  # a purity in (0, 1]
    vs, missing = [], []
    for v in variants if isinstance(variants, (list, tuple)) else ():
        why = _usable(v)
        if why:
            name = v.get("variant") if isinstance(v, dict) else None
            missing.append({"variant": str(name)[:60] if name else "unnamed", "why": why})
            continue
        lo, hi = dna.wilson(v["alt"], v["depth"])
        vaf, n = v["alt"] / v["depth"], v["copies"]
        row = {**v, "variant": str(v.get("variant", ""))[:60], "vaf": vaf, "lo": lo, "hi": hi}
        if has_purity:
            c, c_lo, c_hi = (dna.ccf(x, purity, n) for x in (vaf, lo, hi))
            # not capped at 1: a cell fraction above 1 says the purity or the copies are off
            row.update(ccf=c, ccf_low=c_lo, ccf_high=c_hi, m=c, m_lo=c_lo, m_hi=c_hi,
                       cells_at_least=min(1.0, c_lo), one_copy_fits=c_lo <= 1)
        else:
            row.update(ccf=None, ccf_low=None, ccf_high=None, m=vaf, m_lo=lo, m_hi=hi,
                       cells_at_least=min(1.0, n * vaf),
                       one_copy_fits=n * vaf <= 1 or n * lo <= 1)
        vs.append(row)
    vs.sort(key=lambda r: -r["m"])
    pairs = []
    top = vs[:PAIR_LIMIT]
    for i, a in enumerate(top):
        for b in top[i + 1:]:
            pairs.append(_pair(a, b, has_purity))
    orderings = []
    if len(vs) > 1:
        groups = [[vs[0]]]
        for v in vs[1:]:
            if groups[-1][-1]["m_lo"] <= v["m_hi"]:  # overlaps the one before: not ordered
                groups[-1].append(v)
            else:
                groups.append([v])
        orderings.append("Linear, by " + ("cell fraction" if has_purity else "allele fraction")
                         + ": " + " > ".join(" = ".join(v["variant"] for v in g) for g in groups)
                         + " (each arising in a cell carrying the ones before; = cannot be "
                           "ordered" + ("" if has_purity else "; meaningful only between genes "
                                        "with the same copy number") + ")")
        orderings += [f"Either order: {p['a']} and {p['b']}, or separate subclones ({p['why']})"
                      if p["relation"] == "copy number differs" else
                      f"Branching: {p['a']} and {p['b']} in separate subclones"
                      for p in pairs if "separate subclones" in p["alternatives"]]
    notes = ([f"pairs are compared among the {PAIR_LIMIT} highest of {len(vs)} variants"]
             if len(vs) > PAIR_LIMIT else [])
    return {"evidence": INFERENCE, "variants": vs, "pairs": pairs, "orderings": orderings,
            "missing": missing, "notes": notes, "purity": purity if has_purity else None,
            "assumptions": ASSUMPTIONS + ("; the stated purity" if has_purity else
                                          "; purity not given, so only lower bounds on cell "
                                          "fractions")}


def _pair(a: dict, b: dict, has_purity: bool) -> dict:
    """How two variants (``a`` the higher) relate."""
    first, then = (f"{a['variant']} first, {b['variant']} inside its lineage",
                   "separate subclones")
    if not has_purity and a["copies"] != b["copies"]:
        rel, alts = "copy number differs", [f"{a['variant']} first", f"{b['variant']} first",
                                            "separate subclones"]
        why = (f"{a['copies']:g} vs {b['copies']:g} copies: allele fractions do not order these "
               "two")
    elif a["m_lo"] <= b["m_hi"]:
        rel, alts = "indistinguishable", ["the same clone", f"{a['variant']} first",
                                          f"{b['variant']} first"]
        why = "their 95% intervals overlap at this depth"
    elif not (a["one_copy_fits"] and b["one_copy_fits"]):
        rel, alts = "ordered, nesting open", [first, then]
        why = ("a fraction too high for one mutant copy: the one-copy assumption, the purity or "
               "the copy number fails here")
    elif (a["m_lo"] + b["m_lo"] if has_purity
          else a["copies"] * a["lo"] + b["copies"] * b["lo"]) > 1:
        rel, alts = "nested", [first]
        why = ("their cell fractions must overlap (lower bounds sum past all of the cells), so "
               "one lineage carries both")
    else:
        rel, alts = "ordered, nesting open", [first, then]
        why = "room for both in separate cells, so a branch is possible"
    return {"a": a["variant"], "b": b["variant"], "relation": rel, "alternatives": alts,
            "why": why}


def clonal_of(file: PatientFile, entry) -> dict:
    """The clonal order of one sequencing entry, from its read counts, its purity (or that of
    the copy-number test of the same sample and date) and the gene's copies, or what is missing
    in words (never an empty chart). ``status`` says which."""
    from tumorkit.workbench import genome

    base = {"entry_id": getattr(entry, "id", ""), "sample": genome.sample_name(entry),
            "date": getattr(entry, "date", None), "evidence": INFERENCE}
    if dna.sample_type(entry) == "plasma":
        return base | {"status": f"not computed: {PLASMA}"}
    rows = genome.allele_fractions(file, entry)
    if not rows:
        return base | {"status": "not computed: no variant in this sample"}
    purity = rows[0]["purity"]
    if purity is None:
        return base | {"status": "not computed: purity not stated for this sample, nor on a "
                                 "copy-number test of the same sample and date"}
    out = clonal([{"variant": f"{r['gene']} {r['change']}", "alt": r["alt"],
                   "depth": r["depth"], "copies": r["copies"]} for r in rows], purity)
    out |= base | {"purity_from": rows[0]["purity_from"], "copies_from": rows[0]["copies_from"],
                   "copies_note": rows[0]["note"]}
    out["status"] = ("computed" if len(out["variants"]) > 1 else
                     "not computed: fewer than two variants with read counts and copies at the "
                     "gene")
    return out


# --------------------------------------------------------------------------- dynamics

def dynamics(file: PatientFile) -> list[dict]:
    """Each variant across the file's samples in date order: per sample its allele fraction and
    interval (observed reads, inferred interval), and, in a tissue or unstated sample, the cancer
    cell fraction at the fraction and at the interval's bounds (only with purity and copies;
    ``ccf_why`` says what is missing). A plasma point takes its call and whether it informs from
    the ctDNA workbench, so the two pages never disagree; an undated plasma draw is left out,
    as ctDNA leaves it out. A tissue sample that did not report a variant gets no point: not
    looked for, or below what its assay detects, never the variant going away."""
    from tumorkit.workbench import ctdna, genome

    plasma = {(r["entry_id"], r["gene"], r["change"]): r for r in ctdna.series(file)
              if r["call"] not in (ctdna.NOT_ON_ASSAY, ctdna.NOT_STATED)}
    tissue = {}
    samples = [e for e in dna.samples(file) if not dna.is_copy_number(e)]
    for e in samples:
        if dna.sample_type(e) != "plasma":
            tissue[e.id] = {(r["gene"], r["change"]): r for r in genome.allele_fractions(file, e)}
    names = dict.fromkeys((v["gene"], v["change"]) for e in samples
                          for v in genome.good_variants(e))
    names.update(dict.fromkeys((g, c) for _, g, c in plasma))
    out = []
    for gene, change in names:
        points = []
        for e in samples:
            st = dna.sample_type(e)
            if st == "plasma":
                r = plasma.get((e.id, gene, change))
                if r is None:
                    continue
                iv = r["interval"]
                points.append({"entry_id": e.id, "date": e.date, "sample_type": st,
                               "vaf": r["vaf"], "lo": iv[0] if iv else None,
                               "hi": iv[1] if iv else None, "ccf": None, "ccf_low": None,
                               "ccf_high": None, "ccf_why": PLASMA, "call": r["call"],
                               "informative": r["informative"], "detected": r["detected"]})
                continue
            r = tissue.get(e.id, {}).get((gene, change))
            if r is None:
                continue
            points.append({"entry_id": e.id, "date": e.date, "sample_type": st, "vaf": r["vaf"],
                           "lo": r["lo"], "hi": r["hi"], "ccf": r["ccf"],
                           "ccf_low": r["ccf_low"], "ccf_high": r["ccf_high"],
                           "ccf_why": r["ccf_why"], "call": "detected", "informative": True,
                           "detected": True})
        if points:
            out.append({"gene": gene, "change": change, "points": points})
    return out


def constraints() -> list[dict]:
    """The general rules this view applies, each with its sources resolved."""
    return [{**c, "sources": [table.source(k) for k in c["sources"]]} for c in table.CONSTRAINTS]


# --------------------------------------------------------------------------- the contract

def _cites(item: dict, k: int = 3) -> str:
    return "; ".join(f"{e['source']['cite']}, {e['source']['journal']}, PMID "
                     f"{e['source']['pmid']}" for e in item["support"][:k])


def findings(file: PatientFile) -> list[Finding]:
    out = []
    for it in hypotheses(file)["items"]:
        out.append(Finding(
            it["key"], f"{it['event']} ({it['support'][0]['source']['cite']} and others): "
                       f"{it['status']}. Would be seen in the record as {it['seen_as']}. For "
                       "clinician review.", HYPOTHESIS, "evolution",
            tuple(dict.fromkeys([t["entry_id"] for t in it["under"]]
                                + [o["entry_id"] for o in it["seen"]])),
            {"why": it["why"], "sources": _cites(it, 9), "frequency": it["frequency"],
             "strength": it["strength"]}))
    for e in (x for x in dna.samples(file) if not dna.is_copy_number(x)):
        c = clonal_of(file, e)
        if c["status"] != "computed":
            continue
        out.append(Finding(
            f"evo:clonal:{e.id}",
            f"Clonal order in sample {c['sample'][:40]} ({_when(file, c['date'])}), purity "
            f"{c['purity']:.2f} ({c['purity_from']}): {c['orderings'][0][:300]}.", INFERENCE,
            "evolution", (e.id,) + ((c["copies_from"],) if c["copies_from"] not in ("", e.id)
                                    else ()),
            {"assumptions": c["assumptions"], "uncertainty": "95% Wilson intervals carried into "
             "each cell fraction", "variants": [
                 {"variant": v["variant"], "ccf": round(v["ccf"], 3),
                  "low": round(v["ccf_low"], 3), "high": round(v["ccf_high"], 3)}
                 for v in c["variants"][:PAIR_LIMIT]]}))
    for row in dynamics(file):
        pts = row["points"]
        with_ccf = [p for p in pts if p["ccf"] is not None]
        if len(pts) < 2 or not with_ccf:
            continue
        said = "; ".join(
            f"{p['sample_type'] or 'type not stated'} {_when(file, p['date'])}: "
            + (f"cell fraction {p['ccf']:.2f} ({p['ccf_low']:.2f} to {p['ccf_high']:.2f})"
               if p["ccf"] is not None else
               f"allele fraction {p['vaf']:.3f}, {p['call']}" if p["vaf"] is not None
               else p["call"]) for p in pts[:6])
        last = with_ccf[-1]
        out.append(Finding(
            f"evo:ccf:{row['gene']}:{row['change']}",
            f"{row['gene']} {row['change']} across {len(pts)} samples: {said}.", INFERENCE,
            "evolution", tuple(dict.fromkeys(p["entry_id"] for p in pts)),
            {"value": round(last["ccf"], 3), "uncertainty": {
                "low": round(last["ccf_low"], 3), "high": round(last["ccf_high"], 3),
                "method": "cancer cell fraction at the 95% Wilson bounds"},
             "assumptions": ASSUMPTIONS}))
    return out


def _elsewhere(file: PatientFile) -> set:
    """The alert keys the sequencing and ctDNA pages raise, so an observation is alerted once."""
    from tumorkit.workbench import ctdna, sequencing

    return {a.key for a in sequencing.alerts(file) + ctdna.alerts(file)}


def _alerted(keys: set, o: dict) -> list[str]:
    g, c = o["gene"], o["change"]
    want = ([f"seq:cn:{g}:{o['call']}"] if o.get("copy_number") else
            [f"seq:{g}:{c}:new", f"ctdna:{g}:{c}:new", f"ctdna:{g}:{c}:rising",
             f"ctdna:trigger:{g}:{c}"])
    return [k for k in keys if any(k == w or k.startswith(w + ":") for w in want)]


def alerts(file: PatientFile) -> list[Alert]:
    """One alert per observation: a change the table counts as a row's event, observed on or after
    a recorded drug of the row's class, when the row is not a sequencing watch-list row and no
    sequencing or ctDNA alert already names the observation."""
    hs = hypotheses(file)
    candidates = [it for it in hs["items"] if it["seen_after"] and it["under"] and not it["watch"]]
    if not candidates:
        return []
    keys, done, out = _elsewhere(file), set(), []
    for it in candidates:
        for o in it["seen_after"]:
            if (o["gene"], o["change"]) in done or _alerted(keys, o):
                continue
            done.add((o["gene"], o["change"]))
            given = next(t for t in it["under"] if t["date"] and o["date"] >= t["date"])
            cls = ", ".join(c for c in given["classes"] if c in it["classes"])
            strong = it["strength_rank"] <= 2 and it["subtype"] in ("met", "none required")
            names = ", ".join(given["agents"][:4]) or given["name"][:40]
            out.append(Alert(
                f"{_obs_text(file, o)}, after {names} ({cls}) recorded from "
                f"{_when(file, given['date'])}; a route the literature describes under this "
                f"class: {it['event']} ({it['support'][0]['source']['cite']} and others); for "
                "clinician review",
                HYPOTHESIS, "a change the cited table counts as the row's event, observed on or "
                "after a recorded drug of the row's class", Source(LITERATURE, _cites(it)),
                o["date"], "moderate" if strong else "weak",
                ("the table does not judge whether the exact change is the event described; "
                 if it["status"].endswith("event described") else "")
                + f"evidence from {it['strength']}"
                + ("" if it["subtype"] in ("met", "none required") else
                   "; the receptor status this row needs is not settled in this file"),
                2, ("evolution", o["entry_id"]), f"evo:{it['id']}:{o['gene']}:{o['change']}"))
    return out


def summary(file: PatientFile) -> dict:
    hs = hypotheses(file)
    if file.cancer not in table.TABLE:
        return {"headline": f"No resistance table for {file.cancer[:40]} cancer",
                "lines": hs["notes"], "count": 0}
    items = hs["items"]
    seen = sum(bool(it["seen"]) for it in items)
    return {"headline": f"{count(len(items), 'hypothesis', 'hypotheses')} from the literature, "
                        f"{seen} resting on an observed change",
            "lines": [f"{it['event']}: {it['status'][:120]}" for it in items[:3]],
            "count": len(items)}


def methods() -> list[dict]:
    from tumorkit.workbench.sequencing import CLONAL, WILSON

    papers = len(table.SOURCES)
    out = [{"rule": f"{cancer} resistance routes: a row is raised by a recorded drug of its "
                    "class, an observed change in its genes and the receptor status it needs; "
                    "ranked by a fixed rule, not a probability (hypotheses for clinician review)",
            "source": Source(LITERATURE, f"{papers} papers, each PMID and DOI checked against "
                                         f"PubMed on {table.VERIFIED} (MuFFLe++); docs/"
                                         "evolution.md lists them"),
            "status": IMPLEMENTED, "applies_to": cancer} for cancer in table.TABLE]
    out += [
        {"rule": "ESR1 ligand-binding-domain event: a change at codon 536, 537 or 538",
         "source": Source(LITERATURE, "the hotspots the cited abstracts name: Toy et al. Nat "
                                      "Genet 2013 (PMID 24185512); Robinson et al. Nat Genet "
                                      "2013 (PMID 24185510)"),
         "status": IMPLEMENTED, "applies_to": "breast"},
        {"rule": "receptor groups: positive when any member is stated positive, negative when "
                 "all are; statements that disagree settle nothing",
         "source": None, "status": IMPLEMENTED, "applies_to": ", ".join(table.RECEPTOR_GROUPS)},
        {"rule": "allele-fraction interval from read counts", "source": WILSON,
         "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "cancer cell fraction from allele fraction, purity and copies (tissue only)",
         "source": CLONAL, "status": IMPLEMENTED, "applies_to": "every cancer"},
        {"rule": "clonal order: intervals that overlap cannot be ordered; lower bounds that sum "
                 "past 1 nest", "source": NESTING, "status": IMPLEMENTED,
         "applies_to": "every cancer"},
    ]
    return out


WORKBENCH = register(Workbench(
    key="evolution", title="Evolution", kinds=(), status=IMPLEMENTED, summary=summary,
    findings=findings, alerts=alerts, methods=methods, page="app.views.evolution:render"))
