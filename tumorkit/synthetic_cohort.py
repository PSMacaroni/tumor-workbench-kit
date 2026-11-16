"""Many plainly synthetic patients, each with a whole course over time, so the views across
patients (cohort, similar files, survival curves, waterfall plots) and the tests have something
to show (docs/synthetic-cohort.md).

    python -m tumorkit.synthetic_cohort <folder> --n 60 --seed 7 --cancers breast,lung

A course plays one of a few named archetypes (``ARCHETYPES``) through diagnosis, lines of
treatment, scans with lesion measurements, serial labs with the cancer's marker, sequencing,
progression, and death or last contact. The numbers are drawn at random from ranges chosen only
so that one record reads one way (the marker rises before the scan that shows growth, a new line
starts after the last one stopped, death comes after the last scan). It is not a model of
disease and not a source of statistics. Per-cancer word lists are data in
``tumorkit/examples/cohort/<cancer>.json``. The same seed gives the same files on the same Python
version.

Every file says it is synthetic: ``kind`` is "synthetic", the title starts "Synthetic patient",
the dates are relative, and the profile's ``synthetic_course`` names the archetype the generator
played (its label, not a clinical field).
"""

from __future__ import annotations

import argparse
import json
import random
from collections import defaultdict
from dataclasses import replace
from datetime import date, timedelta
from functools import cache
from itertools import pairwise
from pathlib import Path

from tumorkit.intake.imaging_report import SITE_WORDS, imaging_read
from tumorkit.intake.labs_reference import lab_entry, reference
from tumorkit.model import RELATIVE_ANCHOR, Entry, PatientFile, add_version, count, new_file
from tumorkit.store import Store

DATA = Path(__file__).resolve().parent / "examples" / "cohort"
CANCERS = tuple(sorted(p.stem for p in DATA.glob("*.json")))
ARCHETYPES = ("responds then progresses", "stable for long", "progresses early",
              "responds and stays")
COURSE = "synthetic_course"  # the profile key that names the archetype played
LESION_STATES = ("measured", "too small", "absent", "not evaluable", "present",
                 "unequivocal progression")  # the words every part of the kit uses
AUTHOR = SOURCE = "synthetic cohort"
SCAN = "CT chest, abdomen and pelvis"
# ponytail: ranges for drawing made-up values only, not reference intervals (lab_entry adds those)
PANEL = (("Hemoglobin", "g/dL", 11.0, 14.5, 1), ("Neutrophils (absolute)", "x10^9/L", 1.8, 6.0, 2),
         ("Platelets", "x10^9/L", 150.0, 350.0, 0), ("ALT", "U/L", 10.0, 40.0, 0),
         ("Creatinine", "mg/dL", 0.6, 1.1, 2))
_ANCHOR = date.fromisoformat(RELATIVE_ANCHOR)


@cache
def _data(cancer: str) -> dict:
    return json.loads((DATA / f"{cancer}.json").read_text(encoding="utf-8"))


def _cancers(cancers) -> tuple:
    """The cancers asked for, lower case, each once, in the order given; ValueError otherwise."""
    if cancers is None:
        return CANCERS
    if not isinstance(cancers, (list, tuple)):  # a set has no fixed order, so no fixed ids
        raise ValueError("cancers: a list or tuple of names, or None for all")
    out = []
    for c in cancers:
        name = c.strip().lower() if isinstance(c, str) else c
        if name not in CANCERS:
            raise ValueError(f"cancers: no synthetic data for {str(c)[:40]!r} (one of "
                             f"{', '.join(CANCERS)})")
        if name not in out:
            out.append(name)
    if not out:
        raise ValueError("cancers: name at least one")
    return tuple(out)


def _date(day: int) -> str:
    return (_ANCHOR + timedelta(days=day)).isoformat()


def _stamp(day: int, hour: int = 10) -> str:
    return f"{_date(day)}T{hour:02d}:00:00+00:00"


def _script(rng: random.Random, archetype: str, base: float) -> tuple[list, str]:
    """The course: lines as (scans, why it stopped or None, treated), each scan (burden as a
    fraction of the baseline target sum, progression, new lesion); and the outcome. The ranges
    keep each archetype clear of the RECIST 1.1 cut-offs (a 30% fall, a 20% and 5 mm rise over
    the smallest sum), with room for rounding each lesion to whole mm, so one record reads one
    way."""
    low = [1.0]  # the smallest burden since baseline or the last progression

    def level(x):
        low[0] = min(low[0], x)
        return (x, False, False)

    def grows(new):
        x = max(low[0] * rng.uniform(1.4, 1.5), low[0] + 10 / base)
        low[0] = x
        return (x, True, new)

    def falls(to, k):
        return [level(1 - (1 - to) * (i + 1) / k) for i in range(k)]

    def holds(at, k, spread=0.03):
        return [level(at * rng.uniform(1 - spread, 1 + spread)) for _ in range(k)]

    if archetype == "responds then progresses":
        nadir = rng.uniform(0.45, 0.65)
        first = falls(nadir, rng.randint(2, 3)) + holds(nadir, rng.randint(0, 2))
        first.append(grows(rng.random() < 0.6))
        dies = rng.random() < 0.5
        second = holds(first[-1][0], rng.randint(1, 3))
        if dies:
            second.append(grows(rng.random() < 0.5))
        return ([(first, "progression", True), (second, "progression" if dies else None, True)],
                "death" if dies else "last contact")
    if archetype == "progresses early":
        first = [grows(rng.random() < 0.6)]
        second = holds(first[0][0], rng.randint(1, 2)) + [grows(rng.random() < 0.5)]
        return [(first, "progression", True), (second, "progression", True)], "death"
    if archetype == "stable for long":
        scans = holds(1.0, rng.randint(6, 10), 0.04)
        if rng.random() < 1 / 3:
            k = rng.randint(2, 4)
            return [(scans[:k], "toxicity", True), (scans[k:], None, True)], "last contact"
        return [(scans, None, True)], "last contact"
    nadir = rng.uniform(0.3, 0.55)  # responds and stays: treatment completed, then surveillance
    return ([(falls(nadir, rng.randint(3, 4)), "completed", True),
             (holds(nadir, rng.randint(2, 4)), None, False)], "last contact")


def _lesions(rng: random.Random, sites: list) -> tuple[list, list]:
    """Baseline targets with their size in mm, at most two per organ (the lymph nodes together
    count as one organ, as in RECIST 1.1), and non-targets."""
    measurable = [s for s in sites if s["measurable"]]
    k, picks, per = rng.randint(1, 4), [], {}
    for s in rng.sample(measurable * 2, 2 * len(measurable)):  # every site twice, shuffled
        organ = "lymph node" if s["node"] else s["site"]
        if len(picks) < k and per.get(organ, 0) < 2:
            picks.append(s)
            per[organ] = per.get(organ, 0) + 1
    targets = [{"id": f"L{i}", "site": s["site"], "node": s["node"],
                "base": rng.randint(15, 28) if s["node"] else rng.randint(12, 45)}
               for i, s in enumerate(picks, 1)]
    others = [{"id": f"L{len(targets) + i}", "site": s["site"], "node": s["node"]}
              for i, s in enumerate(rng.sample(sites, rng.randint(0, min(2, len(sites)))), 1)]
    return targets, others


def _imaging(day: int, text: str, lesions: list) -> Entry:
    read = imaging_read(text)
    result = ("no overall read stated" if read["status"] is None else f"read as {read['status']}"
              ) + (f"; new {', '.join(s.lower() for s in read['new_sites'])} named"
                   if read["new_sites"] else "")
    return Entry(kind="imaging", name=SCAN, result=result, date=_date(day), workbench="imaging",
                 source=SOURCE, details={"modality": "CT", "body_part": "Chest, abdomen and pelvis",
                                         "description": SCAN, "text": text, "read": read,
                                         "header": None, "attachment": None, "lesions": lesions})


def _sequencing(rng: random.Random, sample: str, sample_type: str, picks: list, day: int) -> Entry:
    top = 0.5 if sample_type == "tissue" else 0.2
    variants = []
    for v in picks:
        depth = rng.randint(150, 600)
        alt = max(3, round(depth * rng.uniform(0.02, top)))
        variants.append({**v, "vaf": round(alt / depth, 3), "alt": alt, "depth": depth})
    return Entry(kind="sequencing", name=sample, date=_date(day), workbench="sequencing",
                 result=", ".join(f"{v['gene']} {v['change']}" for v in variants), source=SOURCE,
                 details={"sample": sample, "assay": "synthetic panel", "panel": None,
                          "variants": variants, "rejected": 0, "sample_type": sample_type})


def _event(day: int, name: str, type_: str, note: str) -> Entry:
    return Entry(kind="event", name=name, result=note, date=_date(day), source=SOURCE,
                 details={"note": note, "type": type_})


def _label(x) -> str:
    """What a visit's version says arrived."""
    if isinstance(x, tuple):
        return f"{x[1]} stopped ({x[3]})"
    if x.kind == "sequencing":
        return f"{x.details['sample_type']} sequencing"
    return {"lab": "blood tests", "treatment": f"{x.name} started"}.get(x.kind, x.name)


def patient(cancer: str, index: int, seed: int = 0) -> PatientFile:
    """One synthetic patient, ``SYNC-<CANCER>-<nnn>``: the same arguments give the same file."""
    (cancer,) = _cancers([cancer])
    if isinstance(index, bool) or not isinstance(index, int) or index < 1:
        raise ValueError("index: a whole number from 1")
    data = _data(cancer)
    rng = random.Random(f"tumorkit synthetic cohort {seed} {cancer} {index}")
    file_id = f"SYNC-{cancer.upper().replace(' ', '-')}-{index:03d}"
    archetype = rng.choice(ARCHETYPES)
    # layers left out on purpose: real records are incomplete
    no_sequencing, one_marker, missing_scan, unmeasured, unstated, plasma = (
        rng.random() < p for p in (0.25, 0.15, 0.2, 0.1, 0.2, 0.5))
    every = rng.choice((56, 63, 84))  # days between scans
    targets, others = _lesions(rng, data["sites"])
    new_sites = [s["site"] for s in data["sites"]
                 if not s["node"] and s["site"].lower() in SITE_WORDS]
    regimens = iter(rng.sample(data["regimens"], 2))
    marker = data["marker"]
    known = reference(marker["analyte"])  # the reference table's interval wins when it has one
    marker_base = (known[1] if known and known[1] else marker["high"]) * rng.uniform(2, 12)
    lines, outcome = _script(rng, archetype, sum(t["base"] for t in targets))
    profile = {"sex": rng.choice(data["sex"]), "diagnosis": rng.choice(data["diagnosis"]),
               "stage": data["stage"], COURSE: archetype}

    # when each scan, treatment start and stop happens
    base_day = rng.randint(3, 14)
    scans = [{"day": base_day, "f": 1.0, "pd": False, "new": False, "line": None}]
    treatments, stops = [], []
    start = base_day + rng.randint(7, 21)
    day, n = start, 0
    for line_scans, stop, treated in lines:
        if treated:
            n += 1
            treatments.append((start, n, next(regimens)))
        day = start
        for f, pd, new in line_scans:
            day += every
            scans.append({"day": day, "f": f, "pd": pd, "new": new, "line": n if treated else None})
        if stop is None:
            break
        # every next line starts at most 21 days after a scan, its baseline for response
        if stop == "toxicity":
            gap = rng.randint(3, 7)
            end, start = day + gap, day + rng.randint(gap + 3, 21)
        else:
            end = day
            start = day if stop == "completed" else day + rng.randint(7, 21)
        stops.append((end, treatments[-1], stop))
    last_scan = scans[-1]["day"]
    end_day = last_scan + (rng.randint(30, 120) if outcome == "death" else rng.randint(14, 60))
    # kept whole and never dropped: the baseline before each line, and the scan before a growth
    # (the smallest sum the growth is measured against)
    kept = {max(s["day"] for s in scans if s["day"] <= t[0]) for t in treatments}
    kept |= {a["day"] for a, b in pairwise(scans) if b["pd"]}
    quiet = [s for s in scans[1:-1] if not s["pd"] and s["day"] not in kept]
    dropped = rng.choice(quiet)["day"] if missing_scan and quiet else None
    measured = [s for s in scans[1:] if not s["pd"] and s["day"] not in kept | {dropped}]
    blank = rng.choice(measured) if unmeasured and measured else None  # a target not evaluable

    items = defaultdict(list)  # day -> entries, or ("stop", name, start date, reason)
    items[0].append(_event(0, f"Diagnosis: {profile['diagnosis'][0].lower()}"
                              f"{profile['diagnosis'][1:]}", "diagnosis", "Synthetic diagnosis"))
    marker_last, marker_given = None, False

    def marker_at(f):
        return marker_base * f ** 1.2 * rng.uniform(0.92, 1.08)

    def labs(day, on_treatment, value=None):
        nonlocal marker_last, marker_given
        if not (one_marker and marker_given):
            v = marker_at(current_f) if value is None else value
            marker_last, marker_given = v, True
            items[day].append(lab_entry(
                marker["analyte"], round(v, 1), marker["unit"], date=_date(day), source=SOURCE,
                high=None if known else marker["high"]))
        for name, unit, lo, hi, digits in PANEL:
            v = rng.uniform(lo, hi) * (rng.uniform(0.5, 1.0)
                                        if on_treatment and name.startswith("Neutrophils") else 1)
            items[day].append(lab_entry(name, round(v, digits), unit, date=_date(day),
                                        source=SOURCE))

    current_f, prev_f, found = 1.0, 1.0, []  # found: the new lesions so far, kept by id
    labs(base_day, False)
    for start, n, drugs in treatments:
        details = {"intent": "palliative", "note": "", "drugs": list(drugs)}
        if not unstated:
            details["line"] = n
        items[start].append(Entry(kind="treatment", name=" + ".join(drugs), result="palliative",
                                  date=_date(start), source=SOURCE, details=details))
    for end, (start, _, drugs), why in stops:
        items[end].append(("stop", " + ".join(drugs), _date(start), why))
    starts = [t[0] for t in treatments]
    for i, s in enumerate(scans):
        day = s["day"]
        for t in starts:  # blood tests on the day a line starts, before its first scan
            if (scans[i - 1]["day"] if i else -1) < t < day:
                labs(t, False)
        on = s["line"] is not None
        current_f = s["f"]
        if s["pd"]:  # the marker is already rising a month before the scan shows growth
            rise = marker_at(s["f"])
            if marker_last is not None:
                labs(day - 28, on, marker_last + (rise - marker_last) * rng.uniform(0.4, 0.6))
            labs(day, on, rise)
            items[day].append(_event(day, "Progression", "progression",
                                     "Synthetic progression on imaging"))
        else:
            labs(day, on)
        if day == dropped:
            continue
        new = s["new"] and bool(new_sites)
        if new:
            found.append({"id": f"L{len(targets) + len(others) + len(found) + 1}",
                          "site": rng.choice(new_sites), "role": "new", "node": False,
                          "mm": rng.randint(8, 20), "state": "present"})
        lesions = [{"id": t["id"], "site": t["site"], "role": "target", "node": t["node"],
                    "mm": max(0, round(t["base"] * s["f"])), "state": "measured"}
                   for t in targets]
        if s is blank:
            lesions[0].update(mm=None, state="not evaluable")
        lesions += [{"id": o["id"], "site": o["site"], "role": "non-target", "node": o["node"],
                     "mm": None, "state": "present"} for o in others]
        lesions += [dict(x) for x in found]
        if i == 0:
            text = (f"Baseline CT before treatment, {count(len(lesions), 'lesion', 'lesions')} "
                    "recorded.")
        elif s["pd"]:
            text = ("Target lesions have grown" + (
                f" and there is a new {found[-1]['site'].lower()} lesion" if new else "")
                + ", consistent with progression.")
        elif s["f"] < prev_f * 0.9:  # the falls step down by more; holds and noise by less
            text = "Target lesions decreased in size compared with the prior scan."
        else:
            text = "Disease is stable compared with the prior scan."
        prev_f = s["f"]
        items[day].append(_imaging(day, text, lesions))

    if not no_sequencing:
        picks = rng.sample(data["variants"], rng.randint(1, 3))
        items[base_day + rng.randint(7, 21)].append(
            _sequencing(rng, f"{file_id}-T1", "tissue", picks, base_day))
        first_pd = next((s["day"] for s in scans if s["pd"]), None)
        unused = [v for v in data["variants"] if v not in picks]
        if plasma and first_pd is not None:
            later = picks + rng.sample(unused, min(1, len(unused)))
            items[first_pd + 7].append(_sequencing(rng, f"{file_id}-P2", "plasma", later,
                                                   first_pd + 7))
    if outcome == "death":
        items[end_day].append(_event(end_day, "Death", "death", "Synthetic death recorded"))
    else:
        items[end_day].append(_event(end_day, "Last contact", "last contact",
                                     "Synthetic last contact; alive"))

    file = new_file(file_id, f"Synthetic patient {cancer} {index}", cancer, kind="synthetic",
                    dates="relative", profile=profile, author=AUTHOR, now=_stamp(0, 9))
    for day in sorted(items):
        entries, withdraw = [], []
        for x in items[day]:
            if isinstance(x, tuple):
                old = next(e for e in file.active if e.kind == "treatment" and e.name == x[1]
                           and e.date == x[2])
                entries.append(replace(old, id="", end_date=_date(day),
                                       details={**old.details, "stopped_for": x[3]}))
                withdraw.append(old.id)
            else:
                entries.append(x)
        event = f"Day {day}: " + "; ".join(dict.fromkeys(_label(x) for x in items[day]))
        file = add_version(file, entries, event, AUTHOR, withdraw=withdraw, now=_stamp(day))
    return file


def build(n: int, *, cancers=None, seed: int = 0) -> list[PatientFile]:
    """``n`` synthetic patients, the cancers taken in turn (all of ``CANCERS`` by default)."""
    chosen = _cancers(cancers)
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ValueError("n: a whole number from 0")
    k = len(chosen)
    return [patient(chosen[i % k], i // k + 1, seed) for i in range(n)]


def write(store: Store, n: int, *, cancers=None, seed: int = 0,
          overwrite: bool = False) -> list[str]:
    """Save ``build(n, ...)`` into ``store`` and return the ids written. A file already in the
    store under the same id is kept as it is unless ``overwrite``."""
    there = set(store.ids())
    written = []
    for file in build(n, cancers=cancers, seed=seed):
        if overwrite or file.id not in there:
            store.save(file)
            written.append(file.id)
    return written


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="python -m tumorkit.synthetic_cohort",
        description="Write plainly synthetic patients (kind synthetic, relative dates) into a "
                    "folder of patient files. A patient already there is kept as it is.")
    parser.add_argument("folder", help="the folder of patient files")
    parser.add_argument("--n", type=int, default=60, help="how many patients (default 60)")
    parser.add_argument("--seed", type=int, default=0, help="the same seed, the same files")
    parser.add_argument("--cancers", default="",
                        help=f"comma separated, from {', '.join(CANCERS)} (default all)")
    args = parser.parse_args(argv)
    if args.n < 1:
        parser.error("--n: a whole number from 1")
    try:
        cancers = _cancers(args.cancers.split(",")) if args.cancers else None
    except ValueError as err:
        parser.error(str(err))
    try:
        written = write(Store(args.folder), args.n, cancers=cancers, seed=args.seed)
    except OSError as err:
        parser.error(f"cannot write to {args.folder[:40]!r}: {err.strerror or str(err)[:40]}")
    print(f"wrote {count(len(written), 'synthetic patient', 'synthetic patients')} to "
          f"{args.folder}; kept {args.n - len(written)} already there")


if __name__ == "__main__":
    main()
