"""Evolution: the record read as a history of the tumor. Which routes of resistance a cited table
describes for the drug classes this patient has had (hypotheses), the order of a sample's
mutations from their allele fractions and how a variant's share of cells moves across samples
(model inferences), and the general rules the view applies.

A hypothesis says what its source observed, in whom, and what in this record it rests on, for
clinician review: never a drug to give or a test to order. The table is data keyed by the
cancer (``evolution_table.TABLE``); a file of a cancer with no table gets no hypothesis and says
why. A row with drug classes is raised only when a course of one of them is recorded.

What counts as a row's event is the row's own rule (``fits``): a truncating or splice-site change
or a stated deep deletion for a loss-of-function row, the changes the sources name for an
activating row. A synonymous, intronic or unknown change is not seen at all; any other change in
the gene is a line for clinician review. An alert is raised only for an event first seen in a
sample taken after a drug of the row's class began, when no other page's rule calls that
observation (one alert per observation across the app).

Clonal order and the cancer cell fraction are computed only when the sample states its purity
(or the copy-number test of the same sample and date does) and the file gives the gene's copies
(never derived from a log2 ratio); otherwise the result says what is missing. Adapted from
MuFFLe++ ``evolution.py`` (MIT): ``context``, ``_documented``, ``_receptor_status``,
``hypothesis_set``, ``_present``, ``_applies``, ``clonal``, ``clonal_panel``.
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
ASSUMPTIONS = ("each mutation on one copy of its gene; no mutation is lost or arises twice; the "
               "gene's total copy number holds at the variant; normal cells diploid; 95% Wilson "
               "intervals from the read counts, one per variant: the two lower bounds the nesting "
               "rule adds are each one-sided, not a joint bound; one sample is one place at one "
               "time")
NESTING = Source(LITERATURE, "95% Wilson score interval (Wilson EB, J Am Stat Assoc "
                             "1927;22:209-212); cell fraction by the ABSOLUTE relation (Carter et "
                             "al. Nat Biotechnol 2012;30:413-421). That two cell fractions whose "
                             "lower bounds sum past 1 share cells is a rule of arithmetic (the "
                             "pigeonhole principle), not a cited result")
# consequences that truncate the protein or hit a canonical splice site (Sequence Ontology terms
# from a VCF, Variant_Classification from a MAF), lower case
LOSS = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
        "nonsense_mutation", "frame_shift_del", "frame_shift_ins", "splice_site"}
# consequences that leave the protein as it is (Sequence Ontology and MAF terms), lower case
SILENT = {"synonymous_variant", "silent", "intron_variant", "intron", "3_prime_utr_variant",
          "5_prime_utr_variant", "3'utr", "5'utr", "upstream_gene_variant",
          "downstream_gene_variant", "3'flank", "5'flank", "intergenic_variant", "igr",
          "splice_region_variant", "stop_retained_variant", "start_retained_variant",
          "non_coding_transcript_exon_variant", "rna"}
KIND_TEXT = {"loss": "a truncating or splice-site change, or a stated deep deletion; whether it "
                     "removes the gene's function is not judged",
             "any": "a change that alters the protein",
             "named": "a change the sources name"}
REVIEW = "whether it is the event described is not judged"


def _d(entry) -> dict:
    d = getattr(entry, "details", None)
    return d if isinstance(d, dict) else {}


def _when(file: PatientFile, day) -> str:
    return show_date(file, day) if is_date(day) else "no date"


# --------------------------------------------------------------------------- receptors

def _word(value) -> bool | None:
    """A stated status as True (positive) or False (negative); anything else None. The first word
    decides ("positive (95%)"); a percent, a score or "equivocal" is never turned into a status."""
    if not isinstance(value, str):
        return None
    m = re.match(r"\s*(positive|negative)\b", value, re.I)
    return None if m is None else m.group(1).lower() == "positive"


def _marker(name, cancer: str) -> str:
    """The marker a profile key or a fact names (ER, PR, HER2, HR), or "": "ER status:",
    "Estrogen receptor" and "er" are ER."""
    if not isinstance(name, str):
        return ""
    words = " ".join(name.lower().replace(":", " ").split()).removesuffix(" status")
    return table.MARKER_NAMES.get(cancer, {}).get(words, "")


def _statements(file: PatientFile) -> tuple[list[dict], list[str]]:
    """Every receptor statement: the profile's biomarkers (undated) and each report's receptor
    facts, read through the documents workbench. A fact one report states with two values is
    not stated (the reader never picks), and the notes say so."""
    from tumorkit.workbench import documents  # another workbench: imported when needed

    out, notes = [], []
    markers = file.profile.get("biomarkers")
    for name, value in (markers.items() if isinstance(markers, dict) else ()):
        m = _marker(name, file.cancer)
        if m and _word(value) is not None:
            out.append({"marker": m, "value": _word(value), "where": "the profile",
                        "entry_id": "", "date": None})
    twice = {(w["entry_id"], w["name"].lower()) for w in documents.within(file)}
    by_doc: dict[tuple, list[dict]] = {}
    for f in documents.facts(file):
        m = _marker(f["field"], file.cancer) or _marker(f["name"], file.cancer)
        if not m or _word(f["value"]) is None:
            continue
        if (f["entry_id"], f["name"].lower()) in twice:
            continue
        by_doc.setdefault((f["entry_id"], m), []).append(f)
    for (entry_id, m), facts in by_doc.items():
        values = {_word(f["value"]) for f in facts}
        where = f"document {entry_id} ({_when(file, facts[0]['date'])})"
        if len(values) > 1:
            continue
        out.append({"marker": m, "value": values.pop(), "where": where, "entry_id": entry_id,
                    "date": facts[0]["date"] if is_date(facts[0]["date"]) else None})
    for w in documents.within(file):
        m = _marker(w["name"], file.cancer)
        if m:
            notes.append(f"{m}: document {w['entry_id']} states two values "
                         f"({', '.join(str(v['value'])[:20] for v in w['values'][:3])}); it is "
                         "read as not stating it.")
    for (entry_id, m), facts in by_doc.items():
        if len({_word(f["value"]) for f in facts}) > 1:
            notes.append(f"{m}: document {entry_id} states it two ways; it is read as not "
                         "stating it.")
    return out, notes


def _marker_status(stmts: list[dict]) -> tuple:
    """(value, conflict, the statements read, the earlier ones): the latest dated statements and
    every undated one (the profile's included: a profile field has no date of its own, and the
    version that set it says when it was entered, not when the status was stated, so it cannot be
    ordered against a report). An earlier dated statement is history. Statements read that
    differ settle nothing."""
    dated = [s for s in stmts if s["date"]]
    last = max((s["date"] for s in dated), default=None)
    read = [s for s in stmts if s["date"] is None or s["date"] == last]
    earlier = [s for s in stmts if s not in read]
    values = {s["value"] for s in read}
    value = next(iter(values)) if len(values) == 1 else None
    return value, len(values) > 1, read, earlier


def _said(stmts: list[dict]) -> str:
    return "; ".join(f"{s['where']} states {s['marker']} {WORDS[s['value']]}" for s in stmts)


def receptor_status(file: PatientFile) -> tuple[dict, dict, list[str]]:
    """(group -> True, False or None; group -> where it comes from; notes). Per marker the latest
    dated statement is read (a dated change is history, said in the note); statements read
    together that differ, or a group statement that disagrees with its members, settle nothing:
    the status is None and the note names each statement."""
    groups = table.RECEPTOR_GROUPS.get(file.cancer, {})
    if not groups:
        return {}, {}, []
    stmts, notes = _statements(file)
    status, origin = {}, {}
    for g, members in groups.items():
        label = table.GROUP_NAMES.get(g, g)
        label = label[0].upper() + label[1:]
        results = {m: _marker_status([s for s in stmts if s["marker"] == m])
                   for m in dict.fromkeys(members + (g,))}
        results = {m: r for m, r in results.items() if r[2]}
        read = [s for r in results.values() for s in r[2]]
        for r in results.values():
            if r[3] and {s["value"] for s in r[3]} != {s["value"] for s in r[2]}:
                notes.append(f"{label} status, history: {_said(r[3])}; the latest dated "
                             f"statement is read: {_said(r[2])}.")
        conflict = [m for m, r in results.items() if r[1]]
        values = {m: r[0] for m, r in results.items() if r[0] is not None}
        from_members = (True if any(values.get(m) is True for m in members) else
                        False if all(values.get(m) is False for m in members) else None)
        candidates = {x for x in (from_members, values.get(g) if g not in members else None)
                      if x is not None}
        if conflict or len(candidates) > 1:
            status[g], origin[g] = None, "conflicting statements"
            notes.append(f"{label} status: {_said(read)}. The statements read together disagree, "
                         "so none is picked; rows that need it are conditional.")
        elif candidates:
            status[g] = candidates.pop()
            origin[g] = "stated in " + ", ".join(dict.fromkeys(s["where"] for s in read))
        else:
            status[g], origin[g] = None, "not stated" if not read else "not settled"
            if read:
                notes.append(f"{label} status: {_said(read)}, which settles neither (positive "
                             f"needs any of {', '.join(members)} positive, negative needs all of "
                             "them negative).")
    return status, origin, notes


# --------------------------------------------------------------------------- observations

def short(change) -> str:
    """A protein change in one written form: brackets dropped ("p.(R552*)"), a stop written X or
    Ter as ``*`` ("p.R552X", "p.R552Ter"); other text as it is, stripped."""
    if not isinstance(change, str):
        return ""
    c = change.strip()
    m = re.fullmatch(r"p\.\((.*)\)", c)
    if m:
        c = "p." + m.group(1)
    return re.sub(r"^(p\.[A-Z][a-z]{0,2}\d+)(?:X|Ter)$", r"\1*", c)


def change_effect(v: dict) -> str:
    """"loss" (nonsense, frameshift or canonical splice-site), "altering" (another change of the
    protein, or a coding change of unknown effect) or "silent" (synonymous, intronic outside the
    splice site, untranslated, ``p.?``): from the stated consequence when it names a known term,
    else from the change's own form. A stop written ``*``, ``X`` or ``Ter``, in brackets or not
    ("p.(R552*)"), is a stop."""
    from tumorkit.intake import variants  # the route's consequence lists: one place for them

    change = short(v.get("change"))
    if change in ("", "p.?", "p.=") or re.fullmatch(r"p\.[A-Z*]\d+=", change):
        return "silent"
    nonsense = bool(re.fullmatch(r"p\.[A-Z][a-z]{0,2}\d+\*", change)) or (
        change.startswith("p.") and "fs" in change)
    splice = bool(re.match(r"c\.\*?-?\d+[+-][12](?!\d)", change))
    intronic = bool(re.match(r"c\.\*?-?\d+[+-]\d+", change)) and not splice
    said = v.get("consequence")
    cons = ({c.strip().lower() for c in said.split("&") if c.strip()}
            if isinstance(said, str) else set())
    altering = {c.lower() for c in variants.PROTEIN_ALTERING | variants.MAF_ALTERING}
    if cons & (LOSS | altering | SILENT):  # a consequence that names a known term decides
        if cons & LOSS or (cons & altering and (nonsense or splice)):
            return "loss"
        return "altering" if cons & altering else "silent"
    if nonsense or splice:
        return "loss"
    return "silent" if intronic else "altering"


def _observations(file: PatientFile, series: list[dict]) -> dict:
    """gene -> the changes the file's samples report, each with its entry, date, sample type,
    page and effect. A plasma change counts only where the ctDNA page calls it detected and
    informative and in the tumor's picture; an undated plasma draw is left out, as ctDNA leaves
    it out. A silent change is left out."""
    from tumorkit.workbench import genome

    plasma = {(r["entry_id"], r["gene"], r["change"]): r for r in series}
    out: dict[str, list] = {}
    for e in dna.samples(file):
        st = dna.sample_type(e)
        for v in genome.good_variants(e):
            call = None
            if st == "plasma":
                r = plasma.get((e.id, v["gene"], v["change"]))
                if not (r and r["detected"] and r["informative"] and r["in_picture"]):
                    continue
                call = r["call"]
            effect = change_effect(v)
            if effect == "silent":
                continue
            out.setdefault(v["gene"], []).append({
                "gene": v["gene"], "change": v["change"], "entry_id": e.id, "date": e.date,
                "sample": genome.sample_name(e), "sample_type": st, "effect": effect,
                "page": "ctDNA" if st == "plasma" else "Sequencing", "call": call})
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
                    "sample_type": dna.sample_type(e), "copy_number": True,
                    "page": "Sequencing", "effect": "copy number"})
    return out


def first_detection(obs: list[dict]) -> list[dict]:
    """The observations on the earliest date among dated ones: a change's first detection in
    the file (an undated sample cannot be placed)."""
    dated = [o for o in obs if is_date(o["date"])]
    first = min((o["date"] for o in dated), default=None)
    return [o for o in dated if o["date"] == first]


def _sequencing_keys(file: PatientFile, entry_id: str, cache: dict) -> set:
    """The Sequencing page's alert keys on the file as it stood when ``entry_id`` entered the
    record (``file.at`` of the version that added it), computed once per version. An entry no
    version names gives none."""
    from tumorkit.workbench import sequencing

    n = file.version_of(entry_id)
    if n is None:
        return set()
    if n not in cache:
        cache[n] = {a.key for a in sequencing.alerts(file.at(n))}
    return cache[n]


def _cn_owners(file: PatientFile, copy_number: dict) -> tuple[dict, dict]:
    """(owned, also) for the stated copy-number events (amplification and deep deletion, the
    calls the Sequencing page alerts): owned when that page alerted the gene's call on the file
    as it stood when the event's first detection entered the record; also when it does not own
    it but alerts it now. Asked of the page itself, by its alert key ``seq:cn:<gene>:<call>``."""
    from tumorkit.workbench import genome, sequencing

    owned, also, cache = {}, {}, {}
    now = None
    for gene, obs in copy_number.items():
        for call in {o["call"] for o in obs} & {2, -2}:
            text, key = genome.CALLS[call], f"seq:cn:{gene}:{call}"
            first = first_detection([o for o in obs if o["call"] == call])
            if any(key in _sequencing_keys(file, o["entry_id"], cache) for o in first):
                owned[(gene, text)] = (f"the Sequencing page alerted {gene} {text} when it "
                                       "entered the record, so it is that page's to alert")
                continue
            if now is None:
                now = {a.key for a in sequencing.alerts(file)}
            if key in now:
                also[(gene, text)] = (f"the Sequencing page also alerts {gene} {text} now; this "
                                      "page alerted it first")
    return owned, also


def called_elsewhere(file: PatientFile, series: list[dict], drivers: dict,
                     copy_number: dict, cn_owned: dict | None = None) -> dict:
    """(gene, change) -> the page whose own rule calls this change's first detection, in words.
    Decided once, by the first detection: ctDNA's "new" on that draw, the Sequencing page's
    "first seen in a later sample" for that sample (``sequencing.first_seen_later``), or that
    page's copy-number alert for the gene's call on the file as it stood when the first detection
    entered the record (``_cn_owners``). A later call by those pages, a rise among them, neither
    takes this away nor gives it."""
    from tumorkit.workbench import ctdna, sequencing

    calls = {(r["entry_id"], r["gene"], r["change"]): r["call"] for r in series}
    later = {(s["gene"], s["change"]): s["entry_id"] for s in sequencing.first_seen_later(file)}
    out: dict[tuple, str] = {}
    for obs in drivers.values():
        groups: dict[tuple, list] = {}
        for o in obs:
            groups.setdefault((o["gene"], o["change"]), []).append(o)
        for (g, c), same in groups.items():
            for o in first_detection(same):
                if o["page"] == "ctDNA" and calls.get((o["entry_id"], g, c)) == ctdna.NEW:
                    out[(g, c)] = (f"the ctDNA page called it new on {_when(file, o['date'])}, "
                                   "so it is that page's to alert (its alert shows while that "
                                   "draw is the latest)")
                elif o["page"] == "Sequencing" and later.get((g, c)) == o["entry_id"]:
                    out[(g, c)] = (f"the Sequencing page calls it first seen in a later sample "
                                   f"({_when(file, o['date'])}), so it is that page's to alert")
    out.update(_cn_owners(file, copy_number)[0] if cn_owned is None else cn_owned)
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
    """What the file says, all observed: receptor status by group with where it comes from, its
    history and every disagreement; the observed changes by gene (silent ones left out, plasma
    only as ctDNA calls it); the copy-number calls the file states; what other pages call each
    change; the treatments with their drugs, classes and setting; the first new site on
    imaging."""
    from tumorkit.workbench import ctdna

    series = ctdna.series(file)
    receptors, receptor_from, receptor_notes = receptor_status(file)
    first = _first_site(file)
    drivers, cn = _observations(file, series), _copy_number(file)
    cn_owned, cn_also = _cn_owners(file, cn)
    return {"receptors": receptors, "receptor_from": receptor_from,
            "receptor_notes": receptor_notes, "drivers": drivers, "copy_number": cn,
            "called_elsewhere": called_elsewhere(file, series, drivers, cn, cn_owned),
            "also_alerted": cn_also,
            "treatments": _treatments(file, first), "first_metastasis": first}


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


def _kind(row: dict) -> str:
    fits = row.get("fits")
    return "named" if isinstance(fits, tuple) else str(fits)


def _sorted(row: dict, ctx: dict) -> tuple[list[dict], list[dict], list[dict]]:
    """(the row's events, the lines for review, the partner changes the event needs beside it):
    each observation of the row's genes and each stated copy-number call, judged by the row's own
    rule (``fits``, ``with``, ``cn``)."""
    events, review, partners = [], [], []
    fits, partner = row.get("fits"), row.get("with") or ()
    if fits is not None:
        for g in row["genes"]:
            for o in ctx["drivers"].get(g, ()):
                if short(o["change"]) in partner:
                    partners.append(o)
                    continue
                event = (fits == "any" or (fits == "loss" and o["effect"] == "loss")
                         or (isinstance(fits, tuple) and short(o["change"]) in fits))
                (events if event else review).append(o)
        if partner and not partners:  # the compound event needs its partner in the file
            review, events = events + review, []
    for g, calls in row.get("cn", {}).items():
        events += [o for o in ctx["copy_number"].get(g, ()) if o["call"] in calls]
    for g, calls in row.get("cn_review", {}).items():
        review += [o for o in ctx["copy_number"].get(g, ()) if o["call"] in calls]
    return events, review, partners


def _groups(obs: list[dict]) -> dict[tuple, list[dict]]:
    out: dict[tuple, list] = {}
    for o in obs:
        out.setdefault((o["gene"], o["change"]), []).append(o)
    return out


def _timed(events: list[dict], under: list[dict]) -> tuple[list, list, list]:
    """(after, before, untimed): the events split by their first detection against the earliest
    matching course start. A sample on the start day is the baseline, so before. A row with no
    drug class takes every event as it is."""
    if not under:
        return events, [], []
    starts = [t["date"] for t in under if t["date"]]
    after, before, untimed = [], [], []
    for same in _groups(events).values():
        first = first_detection(same)
        if not first or not starts:
            untimed += same
        elif first[0]["date"] > min(starts):
            after += same
        else:
            before += same
    return after, before, untimed


def _applies(against: dict, under: list[dict]) -> bool | None:
    """Whether a setting-specific caveat applies here: an "adjuvant" caveat applies when every
    matching course began before the first new site on imaging or states an adjuvant intent."""
    if against.get("applies") != "adjuvant":
        return None
    return bool(under) and all(t["setting"] == BEFORE or re.search(r"\badjuvant\b", t["intent"],
                                                                     re.I) for t in under)


def _obs_text(file: PatientFile, o: dict) -> str:
    """An observation with its sample and date: for the page and an alert, never a finding."""
    kind = f", {o['sample_type']}" if o["sample_type"] else ""
    return (f"{o['gene']} {o['change']} in sample {o['sample'][:40]}{kind} "
            f"({_when(file, o['date'])})")


def _cited(obs: list[dict], k: int = 5) -> str:
    """Observations by their page and entries, each change once: what a hypothesis rests on
    ("RB1 p.R552*, observed (Sequencing, e0002, e0005; ctDNA, e0007)")."""
    out = []
    for (g, c), same in list(_groups(obs).items())[:k]:
        pages: dict[str, list] = {}
        for o in same:
            pages.setdefault(o["page"], []).append(o["entry_id"])
        out.append(f"{g} {c}, observed ("
                   + "; ".join(f"{p}, {', '.join(dict.fromkeys(ids))}" for p, ids in pages.items())
                   + ")")
    return "; ".join(out)


def _acquired(after: list[dict]) -> list[dict]:
    """The first detection of each event first seen after a matching course began: the
    observation an alert would open."""
    return [first_detection(same)[0] for same in _groups(after).values()]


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
    """The sequencing watch-list rows that are this row's gene under the same drug class."""
    from tumorkit.workbench.sequencing_data import WATCH

    if row.get("fits") is None:
        return []
    return [w["source"] for w in WATCH.get(file.cancer, ())
            if w.get("gene") in row["genes"] and w.get("under_class") in row["under"]]


def _receptor_change(file: PatientFile, marker: str) -> str:
    """The Documents page's change of a receptor's status between dated reports, in words."""
    from tumorkit.workbench import documents

    said = [c for c in documents.changes(file) if _marker(c["field"], file.cancer) == marker
            and _word(c["from"]) is not None and _word(c["to"]) is not None
            and _word(c["from"]) != _word(c["to"])]
    return "; ".join(f"the Documents page lists {marker} changing from {WORDS[_word(c['from'])]} "
                     f"({c['from_entry']}) to {WORDS[_word(c['to'])]} ({c['to_entry']})"
                     for c in said)


def _near(row: dict, ctx: dict) -> list[dict]:
    """The changes in the genes of a row that reads nothing as its event (``fits`` None)."""
    if row.get("fits") is not None:
        return []
    return [o for g in row["genes"] for o in ctx["drivers"].get(g, ())]


def _status(file: PatientFile, row: dict, s: dict, ctx: dict) -> str:
    """What the row rests on in this file. It names each observation by its page and entries,
    and gives a date only where the timing decides that a change is not the event: the
    observation's sample and date are its own claim, on its page."""
    parts = []
    mutations = [o for o in s["after"] if not o.get("copy_number")]
    calls = [o for o in s["after"] if o.get("copy_number")]
    if mutations:
        parts.append(f"rests on {_cited(mutations)}: {KIND_TEXT.get(_kind(row), REVIEW)}")
    if calls:
        parts.append(f"rests on {_cited(calls)}: a copy-number call the row names, as the file "
                     "states it")
    for same in _groups(s["before"]).values():
        day = first_detection(same)[0]["date"]
        parts.append(f"{_cited(same)}: seen on {_when(file, day)}, before the course began (a "
                     "sample on its first day is the baseline): not the event this row describes")
    if s["untimed"]:
        parts.append(f"{_cited(s['untimed'])}: whether it was first seen after the course began "
                     "is not known (an undated sample, or a course with no start date)")
    if s["partners"]:
        parts.append(f"the activating change the row needs beside it: {_cited(s['partners'])}")
    if s["review"]:
        parts.append(f"a change in the gene: {_cited(s['review'])}; {REVIEW}")
    if row.get("fits") is None:
        changed = _receptor_change(file, row["receptor"]) if row.get("receptor") else ""
        if changed:
            parts.append(changed)
        else:
            near = s["near"]
            parts.append(f"not read from the record: {row['not_read']}"
                         + (f" (changes in its genes: {_cited(near)})" if near else ""))
    return "; ".join(parts) or "nothing in this file is read as this event"


def hypotheses(file: PatientFile) -> dict:
    """The table rows this file raises, ranked by a fixed rule, each labeled hypothesis with what
    its sources report, what would count as seeing it in the record, and what in this record it
    rests on; the rows not raised with the reason. A row with drug classes is raised only when a
    course of one is recorded. A file of a cancer with no table gets none."""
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
    notes = [] if rx else ["No treatment recorded: no row that needs a drug class is raised."]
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
        reason = None
        if sub == "not met":
            reason = (f"needs {_wanted(row['subtype'])}; this file: " + ", ".join(
                f"{table.GROUP_NAMES[k]} {WORDS[rec[k]]} ({src[k]})" for k in row["subtype"]))
        elif row["under"] and not under:
            reason = (f"needs a recorded {' or '.join(row['under'])}; "
                      + ("no treatment recorded, and none is assumed" if not rx else
                         "no course names a drug of this class"))
        elif row["needs"] and not need:
            reason = f"needs an observed {' or '.join(row['needs'])} change; none in this file"
        if reason:
            skipped.append({"id": row["id"], "event": row["event"], "reason": reason})
            continue
        events, review, partners = _sorted(row, ctx)
        after, before, untimed = _timed(events, under)
        s = {"after": after, "before": before, "untimed": untimed, "review": review,
             "partners": partners, "near": _near(row, ctx)}
        shown = after + before + untimed + partners + review + s["near"]
        why = [f"{', '.join(t['agents'][:4]) or t['name'][:40]} "
               f"({', '.join(c for c in t['classes'] if c in row['under'])}) recorded from "
               f"{_when(file, t['date'])}, {t['setting']}" for t in under]
        why += [f"observed {_obs_text(file, o)}" for o in shown[:5]]
        why += [f"{_wanted({k: want})}: {src[k]}" if rec.get(k) is not None else
                f"applies if {_wanted({k: want})}: {src.get(k) or 'not stated'}"
                for k, want in row["subtype"].items()]
        support = [{**e, "source": table.source(e["source"])} for e in row["support"]]
        related = [{**e, "source": table.source(e["source"])} for e in row.get("context", ())]
        against = [{**a, "source": table.source(a["source"]), "applies_here": _applies(a, under)}
                   for a in row["against"]]
        lead = next((e for e in support if e["frequency"] != table.NOT_STATED), support[0])
        score = 2 * bool(under) + bool(need or after) + (sub == "met")
        latest = max((t["date"] for t in under if t["date"]), default="")
        called = ctx["called_elsewhere"]
        also = ctx["also_alerted"]
        elsewhere = [f"{g} {c}: {called.get((g, c)) or also[(g, c)]}" for g, c in _groups(after)
                     if (g, c) in called or (g, c) in also]
        ranked.append(((score, latest), (row["strength"], n), {
            "id": row["id"], "key": f"evo:{row['id']}", "event": row["event"],
            "genes": row["genes"], "evidence": HYPOTHESIS,
            "status": _status(file, row, s, ctx), "seen": after, "before": before,
            "untimed": untimed, "partners": partners, "near": s["near"],
            "entry_ids": list(dict.fromkeys(o["entry_id"] for o in shown)),
            "review": review, "seen_after": _acquired(after) if under else [], "under": under,
            "classes": row["under"], "subtype": sub, "kind": _kind(row),
            "why": why or [f"applies to any {file.cancer[:40]} cancer in this table"],
            "seen_as": row["seen_as"], "found_by": row["found_by"], "setting": row["setting"],
            "support": support, "context": related, "against": against,
            "frequency": f"{lead['frequency']} ({lead['source']['cite']}, {lead['cohort']})",
            "strength": table.STRENGTH[row["strength"]], "strength_rank": row["strength"],
            "civic": _civic(file, row), "watch": _watch(file, row),
            "called_elsewhere": elsewhere}))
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
    tumor. Each mutation is assumed to sit on one copy of its gene, and none to be lost or to
    arise twice. With the sample's ``purity`` the measure is the cancer cell fraction
    (``tumorkit.dna.ccf``) at the allele fraction and at its 95% Wilson bounds; without it, only
    the lower bound copies x allele fraction (whatever the purity, a cell fraction is at least
    that). Two variants whose lower bounds sum past 1 must share cells: the higher came first and
    the other arose inside its lineage. Overlapping intervals cannot be ordered; without a purity,
    different copies at two genes break the comparison. A variant without read counts or copies
    is listed in ``missing``."""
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
    top = vs[:PAIR_LIMIT]
    pairs = [_pair(a, b, has_purity) for i, a in enumerate(top) for b in top[i + 1:]]
    orderings = []
    if len(vs) > 1:
        groups = [[top[0]]]
        for v in top[1:]:
            if groups[-1][-1]["m_lo"] <= v["m_hi"]:  # overlaps the one before: not ordered
                groups[-1].append(v)
            else:
                groups.append([v])
        more = f"; {len(vs) - len(top)} lower variants not shown" if len(vs) > len(top) else ""
        orderings.append("Linear, by " + ("cell fraction" if has_purity else "allele fraction")
                         + ": " + " > ".join(" = ".join(v["variant"] for v in g) for g in groups)
                         + " (each arising in a cell carrying the ones before; = cannot be "
                           "ordered" + ("" if has_purity else "; meaningful only between genes "
                                        "with the same copy number") + more + ")")
        orderings += [f"Either order: {p['a']} and {p['b']}, or separate subclones ({p['why']})"
                      if p["relation"] == "copy number differs" else
                      f"Branching possible: {p['a']} and {p['b']} in separate subclones"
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


def point_text(file: PatientFile, p: dict) -> str:
    """One point of ``dynamics`` in words, with its intervals."""
    out = f"{p['sample_type'] or 'type not stated'} {_when(file, p['date'])}: {p['call']}"
    if p["vaf"] is not None:
        out += f", allele fraction {p['vaf']:.3f}"
        if p["lo"] is not None:
            out += f" ({p['lo']:.3f} to {p['hi']:.3f})"
    if p["ccf"] is not None:
        out += f", cell fraction {p['ccf']:.2f} ({p['ccf_low']:.2f} to {p['ccf_high']:.2f})"
    elif p["ccf_why"]:
        out += f", no cell fraction: {p['ccf_why']}"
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
            it["key"], f"{it['event']} (a hypothesis from {it['support'][0]['source']['cite']} "
                       f"and others): {it['status']}. Would be seen in the record as "
                       f"{it['seen_as']}. For clinician review.", HYPOTHESIS, "evolution",
            tuple(dict.fromkeys([t["entry_id"] for t in it["under"]] + it["entry_ids"])),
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
        last = with_ccf[-1]
        out.append(Finding(
            f"evo:ccf:{row['gene']}:{row['change']}",
            f"{row['gene']} {row['change']} across {len(pts)} samples: "
            + "; ".join(point_text(file, p) for p in pts[:6]) + ".", INFERENCE,
            "evolution", tuple(dict.fromkeys(p["entry_id"] for p in pts)),
            {"value": round(last["ccf"], 3), "uncertainty": {
                "low": round(last["ccf_low"], 3), "high": round(last["ccf_high"], 3),
                "method": "cancer cell fraction at the 95% Wilson bounds"},
             "assumptions": ASSUMPTIONS}))
    return out


def alerts(file: PatientFile) -> list[Alert]:
    """An event of a raised row (by the row's own rule) whose first detection is in a sample
    taken after a drug of the row's class began, unless another page's own rule calls that first
    detection (``called_elsewhere``: ctDNA's "new", Sequencing's "first seen in a later sample",
    Sequencing's copy-number rule). Decided by the first detection, so a later call on another
    page (a rise) neither takes this alert away nor gives it; each change is alerted once
    here."""
    hs = hypotheses(file)
    if hs["context"] is None:
        return []
    elsewhere = hs["context"]["called_elsewhere"]
    done, out = set(), []
    for it in hs["items"]:
        for o in it["seen_after"]:
            k = (o["gene"], o["change"])
            if k in done or k in elsewhere:
                continue
            done.add(k)
            given = next(t for t in it["under"] if t["date"] and o["date"] > t["date"])
            cls = ", ".join(c for c in given["classes"] if c in it["classes"])
            strong = it["strength_rank"] <= 2 and it["subtype"] in ("met", "none required")
            names = ", ".join(given["agents"][:4]) or given["name"][:40]
            out.append(Alert(
                f"{_obs_text(file, o)}, after {names} ({cls}) recorded from "
                f"{_when(file, given['date'])}; a route the literature describes under this "
                f"class: {it['event']} ({it['support'][0]['source']['cite']} and others); for "
                "clinician review",
                HYPOTHESIS, "an observed change that fits the row's event by its own rule, first "
                "detected in a sample taken after a drug of the row's class began, whose first "
                "detection no other page's rule calls", Source(LITERATURE, _cites(it)),
                o["date"], "moderate" if strong else "weak",
                ("a copy-number call as the file states it; " if o.get("copy_number") else
                 f"{KIND_TEXT['loss']}; " if it["kind"] == "loss" else "")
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
    early = sum(bool(it["before"]) and not it["seen"] for it in items)
    return {"headline": f"{count(len(items), 'hypothesis', 'hypotheses')} from the literature, "
                        f"{seen} resting on an observed change that fits the event"
                        + (f", {early} with the change seen before the course began"
                           if early else ""),
            "lines": [f"{it['event']}: {it['status'][:120]}" for it in items[:3]],
            "count": len(items)}


def methods() -> list[dict]:
    from tumorkit.workbench.sequencing import CLONAL, WILSON

    papers = len(table.SOURCES)
    out = [{"rule": f"{cancer} resistance routes: a row is raised by a recorded drug of its "
                    "class (rows without a class by an observed change or the receptor status "
                    "they need); ranked by a fixed rule, not a probability (hypotheses for "
                    "clinician review)",
            "source": Source(LITERATURE, f"{papers} papers; docs/evolution.md says which were "
                                         "checked against PubMed and on which date"),
            "status": IMPLEMENTED, "applies_to": cancer} for cancer in table.TABLE]
    out += [
        {"rule": "ESR1 ligand-binding-domain event: L536Q, Y537S, Y537N, Y537C or D538G",
         "source": Source(LITERATURE, "the changes the cited abstracts name: Toy et al. Nat "
                                      "Genet 2013 (PMID 24185512); Robinson et al. Nat Genet "
                                      "2013 (PMID 24185510)"),
         "status": IMPLEMENTED, "applies_to": "breast"},
        {"rule": "a loss-of-function event: a nonsense, frameshift or canonical splice-site "
                 "change (by its consequence or its protein form) or a stated deep deletion; a "
                 "synonymous, intronic or p.? change is not seen; another change in the gene is "
                 "a line for review, never an alert", "source": None, "status": IMPLEMENTED,
         "applies_to": "every row of the table"},
        {"rule": "receptor groups: positive when any member is stated positive, negative when "
                 "all are; the latest dated statement per marker is read; statements read "
                 "together that disagree settle nothing",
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
