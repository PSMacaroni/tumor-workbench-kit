"""The reader's one invariant, checked on sentences whose truth is known: a fact that is read
equals what the sentence states, and reading nothing is always acceptable. Each sentence is
built from an assignment (a status for each receptor, HER2's own score, a percent, a side), so
the generator knows the truth. The sentences are enumerated with itertools, never drawn at
random, and every one is synthetic."""

import re
from dataclasses import replace
from itertools import chain, permutations, product

from tumorkit.intake import facts
from tumorkit.model import Entry, add_version, new_file
from tumorkit.workbench import documents

POS, NEG = "positive", "negative"
KEYS = ("er", "pr", "her2")
NAMES = {"er": ("ER", "estrogen receptor"), "pr": ("PR", "progesterone receptor"),
         "her2": ("HER2", "HER2/neu", "ERBB2")}
SHORT = {key: names[0] for key, names in NAMES.items()}
# the fact each part of a truth is read as: a status, HER2's IHC score and ISH result, a percent
# (%), an Allred score (#)
READ_AS = {"ER": "er", "PR": "pr", "HER2": "her2", "HER2 IHC": "ihc", "HER2 ISH": "ish",
           "ER %": "er%", "PR %": "pr%", "ER Allred score": "er#", "PR Allred score": "pr#"}
DASHES = "-–—−"  # the hyphen, the en dash, the em dash and the minus
BREAKS = ("\n", "\r\n", "\n  ")
BOUNDARY = re.compile(r" |(?<=[-–—−/])(?=\S)")
NOW = "2026-01-01T00:00:00+00:00"


def wrong(text: str, truth: dict) -> list[tuple]:
    """(sentence, fact, value read, value stated) of each read that is not what ``truth``
    states. A part the truth does not hold is not stated, so it must not be read at all."""
    return [(text, f["name"], f["value"], truth.get(READ_AS[f["name"]]))
            for f in facts.find(text, "breast")
            if f["name"] in READ_AS and f["value"] != truth.get(READ_AS[f["name"]])]


def tally(bad: list, total: int) -> str:
    lines = [f"  {text!r}: read {name} {got!r}, stated {want!r}" for text, name, got, want in bad]
    return (f"{len(bad)} opposite reads in {len({b[0] for b in bad})} of {total} sentences; "
            "the first twenty:\n" + "\n".join(lines[:20]))


def broken(text: str, breaks=BREAKS) -> list[str]:
    """``text`` with a line break put at each token boundary, one at a time."""
    return [text[:m.start()] + b + text[m.end():]
            for m in BOUNDARY.finditer(text) for b in breaks]


# ------------------------------------------------------------------------------ receptors
WORD_FORMS = ("{n} {w}", "{n}: {w}", "{n} is {w}", "{n} - {w}", "{w} for {n}", "{n}-{w}",
              "{n} strongly {w}", "{n}: weakly {w}")
SIGN_FORMS = ("{n}{s}", "{n} {s}", "{n}: {s}")
CASES = (str.lower, str.capitalize, str.upper)


def statements(name, status, dashes=DASHES, cases=(str.lower,)) -> list[str]:
    """One receptor's status in each way it is written: a word after the name or before it,
    hyphenated, with an intensity word, and a sign attached or standing apart."""
    words = [form.replace("-", d).format(n=name, w=case(status)) for form in WORD_FORMS
             for d in (dashes if "-" in form else "-") for case in cases]
    return words + [form.format(n=name, s=s) for form in SIGN_FORMS
                    for s in ("+" if status == POS else dashes)]


def single():
    """One name and its status, every name and form, in upper and lower case, with a full
    stop, and with a line break at every boundary (every kind of break for the short names,
    the plain one for the long ones)."""
    for key, status in product(KEYS, (POS, NEG)):
        for name in NAMES[key]:
            breaks = BREAKS if name == SHORT[key] else BREAKS[:1]
            for text in statements(name, status, cases=CASES):
                for t in dict.fromkeys((text, text + ".", text.upper(), text.lower(),
                                        *broken(text, breaks))):
                    yield t, {key: status}


def unstated():
    """A name with no status: pending, a percent alone, "+/-" (neither sign)."""
    for key in KEYS:
        n, pct = SHORT[key], {key + "%": "95%"}
        for d in DASHES:
            rows = [(f"{n} pending", {}), (f"{n}: pending", {}), (f"{n} {d} pending", {}),
                    (f"{n}: not performed", {}), (f"{n} {d} not performed", {}),
                    (f"{n} +/{d}", {}), (f"{n}: +/{d}", {}), (f"{n}+/{d}", {}),
                    (f"{n} +/{d} (weak)", {}), (f"{n} 95%", pct), (f"{n}: 95%", pct),
                    (f"{n} {d} 95%", pct)]
            rows += [(f"{n} {d} 95% {s}", {key: s, **pct}) for s in (POS, NEG)]
            for text, what in rows:
                for t in (text, *broken(text)):
                    yield t, {key: None, **what}


def notes(key) -> list[tuple]:
    """(a note after a value, what it states): a percent, an Allred score, an IHC score (HER2's
    own only when the value is HER2's), FISH, a comment, a control."""
    pct = {"er": "95%", "pr": "80%", "her2": "10%"}[key]
    own = key == "her2"
    out = [(pct, {key + "%": pct}), ("Allred 8", {key + "#": "8"}), ("see comment", {}),
           ("positive control stained appropriately", {}), ("positive control 3+", {}),
           ("external control 100%", {}), ("IHC 3+", {"ihc": "3+"} if own else {})]
    out += [(score, {"ihc": score} if own else {}) for score in ("0", "1+", "2+", "3+")]
    if own:
        out += [("FISH amplified", {"ish": "amplified"}),
                ("FISH not amplified", {"ish": "not amplified"})]
    return out


def noted():
    """A statement with a note after its value, in brackets and after a comma; four of the
    forms (a word after the name, after a dash and before the name, a sign) also with a line
    break at every boundary."""
    for key, status in product(KEYS, (POS, NEG)):
        for i, text in enumerate(statements(SHORT[key], status, dashes="-")):
            for note, what in notes(key):
                lines = broken(f"{text} ({note})", BREAKS[:1]) if i in (0, 3, 4, 8) else ()
                for t in (f"{text} ({note})", f"{text}, {note}", *lines):
                    yield t, {key: status, **what}
        # a control named before the value
        n = SHORT[key]
        for text, what in ((f"{n}: positive control 100%, tumor {status} (0%)", {key + "%": "0%"}),
                           (f"{n} (positive control 3+): {status}", {}),
                           (f"{n} (positive control stained appropriately): {status}", {}),
                           (f"Controls stained appropriately, {n} {status}", {})):
            for t in (text, *broken(text, BREAKS[:1])):
                yield t, {key: status, **what}


LABELS = ("Positive lymph nodes: 2/10", "positive lymph nodes: 2/10", "negative margins",
          "Negative margins", "Positive margin: anterior")
JUNCTIONS = (" ", ", ", "\n", "\r\n", "\n  ", ",\n")


def labelled():
    """A statement followed by another fact's label that begins with a status word."""
    for key, status in product(KEYS, (POS, NEG)):
        for text in statements(SHORT[key], status):
            for junction, label in product(JUNCTIONS, LABELS):
                yield text + junction + label, {key: status}


SEVERAL_FORMS = ("{n} {w}", "{n}: {w}", "{n} - {w}", "{w} for {n}", "{n}-{w}", "{n}{s}",
                 "{n} {s}")
OWN_NOTES = {"%": {"er": "95%", "pr": "80%", "her2": "10%"},
             "ihc": {"er": "3+", "pr": "2+", "her2": "1+"},
             "#": {"er": "Allred 8", "pr": "Allred 5", "her2": "Allred 0"}}


def own_notes(kind, order) -> dict:
    """What a note of ``kind`` on each receptor of ``order`` states."""
    if kind == "ihc":
        return {"ihc": "1+"} if "her2" in order else {}
    return {key + kind: OWN_NOTES[kind][key].split()[-1] for key in order if key != "her2"}


def said(forms, order, statuses, note=None, names=SHORT) -> list[str]:
    """Each receptor of ``order`` stated in its form, with its own note in brackets."""
    return [form.format(n=names[key], w=status, s="+" if status == POS else "-")
            + (f" ({note[key]})" if note else "")
            for form, key, status in zip(forms, order, statuses, strict=True)]


LONG = {key: names[1] for key, names in NAMES.items()}  # estrogen receptor ... HER2/neu


def several():
    """Two and three names, each with its own statement, in every order. With the same form
    for every name and a comma between: also the long names, in upper case, and a line break
    at every boundary."""
    for k in (2, 3):
        for order in permutations(KEYS, k):
            for statuses in product((POS, NEG), repeat=k):
                truth = dict(zip(order, statuses, strict=True))
                # two names in every pair of forms, three names in one form each time
                for forms in (product(SEVERAL_FORMS, repeat=2) if k == 2
                              else [(form,) * 3 for form in SEVERAL_FORMS]):
                    for joiner in (", ", " ", " and ", "/", "\n"):
                        yield joiner.join(said(forms, order, statuses)), truth
                    if len(set(forms)) == 1:
                        long = ", ".join(said(forms, order, statuses, names=LONG))
                        for t in (long, long.upper(), long + ".",
                                  *broken(", ".join(said(forms, order, statuses)), BREAKS[:1])):
                            yield t, truth
                for kind, note in OWN_NOTES.items():
                    for form in ("{n} {w}", "{n}: {w}", "{n}{s}", "{w} for {n}"):
                        for joiner in (", ", " ", "/"):
                            yield (joiner.join(said((form,) * k, order, statuses, note)),
                                   {**truth, **own_notes(kind, order)})


JOINERS = (("/", "/"), (", ", ", "), (" and ", " and "), (" & ", " & "), (", ", " and "))


def join(items, joiner) -> str:
    return joiner[0].join(items[:-1]) + joiner[1] + items[-1]


def joined():
    """Names joined, then one status for all, one value per name, values with notes, signs, a
    tail of the shape "X for NAME", and a hyphen left hanging ("ER- and PR-positive"). The
    third item says whether the sentence also gets labels and line breaks (``lists``)."""
    for k in (2, 3):
        for order in permutations(KEYS, k):
            names = [SHORT[key] for key in order]
            for j in JOINERS:
                head, plain = join(names, j), j[0] == j[1] and j[0] in ("/", ", ")
                for status in (POS, NEG):
                    truth = dict.fromkeys(order, status)
                    for word in (status, status.capitalize(), status.upper(),
                                 "strongly " + status):
                        for intro in (" ", ": ", " are "):
                            yield (head + intro + word, truth,
                                   plain and intro == ": " and word == status)
                    # one note after the one value is no receptor's own
                    for note in ("95%", "3+", "Allred 8", "see comment", "positive control 3+"):
                        yield f"{head}: {status} ({note})", truth, False
                    for d in DASHES:
                        yield join([n + d for n in names], j) + status, truth, False
                for statuses in product((POS, NEG), repeat=k):
                    truth = dict(zip(order, statuses, strict=True))
                    for intro in (" ", ": "):
                        yield head + intro + join(list(statuses), j), truth, plain and intro == ": "
                    for kind, note in OWN_NOTES.items():
                        values = [f"{s} ({note[key]})" for key, s in zip(order, statuses,
                                                                          strict=True)]
                        yield (f"{head}: {join(values, j)}",
                               {**truth, **own_notes(kind, order)}, False)
                    if not plain:
                        continue
                    for d in (DASHES if NEG in statuses else "-"):
                        signs = ["+" if s == POS else d for s in statuses]
                        for intro in (" ", ": "):
                            yield (head + intro + j[0].join(signs), truth,
                                   intro == ": " and d == "-")
                    for kind, gap in product(("%", "ihc"), (" ", "")):
                        values = [f"{'+' if s == POS else '-'}{gap}({OWN_NOTES[kind][key]})"
                                  for key, s in zip(order, statuses, strict=True)]
                        yield (f"{head}: {j[0].join(values)}",
                               {**truth, **own_notes(kind, order)}, False)
                if k == 3:  # "ER and PR positive, negative for HER2"
                    for both, last in product((POS, NEG), repeat=2):
                        truth = {order[0]: both, order[1]: both, order[2]: last}
                        for intro in (" ", ": ", " are "):
                            yield (f"{join(names[:2], j)}{intro}{both}, {last} for {names[2]}",
                                   truth, plain and intro == ": ")


def lists():
    """The joined lists; the plain ones also with a label after them and with a line break at
    every boundary (every kind of break for two names, the plain one for three)."""
    for text, truth, more in joined():
        yield text, truth
        if more:
            for t in chain((text + ".",), broken(text, BREAKS if len(truth) == 2 else BREAKS[:1]),
                           (text + junction + label for junction, label in
                            product((" ", ", ", "\n"), LABELS[::2]))):
                yield t, truth


def mixed():
    """One receptor stated by itself beside a joined list of the other two, in both orders: a
    value of the list is never the single receptor's, nor the other way round."""
    sign, pct, ihc = {POS: "+", NEG: "-"}, OWN_NOTES["%"], OWN_NOTES["ihc"]
    for alone in KEYS:
        for pair in permutations([key for key in KEYS if key != alone]):
            a, b = (SHORT[key] for key in pair)
            for s0, s1, s2 in product((POS, NEG), repeat=3):
                singles = [(form.format(n=SHORT[alone], w=s0, s=sign[s0]), {})
                           for form in ("{n} {w}", "{n}{s}", "{w} for {n}")]
                singles.append((f"{SHORT[alone]} {s0} ({ihc[alone]})",
                                own_notes("ihc", (alone,))))
                both = {pair[0]: s1, pair[1]: s2}
                lists_ = [(f"{a}/{b}: {s1}/{s2}", both), (f"{a}/{b}: {sign[s1]}/{sign[s2]}", both),
                          (f"{a}/{b}: {s1} ({pct[pair[0]]})/{s2} ({pct[pair[1]]})",
                           {**both, **own_notes("%", pair)}),
                          (f"{a}/{b}: {s1} ({ihc[pair[0]]})/{s2} ({ihc[pair[1]]})",
                           {**both, **own_notes("ihc", pair)}),
                          (f"{a}/{b}: {pct[pair[0]]}/{pct[pair[1]]}", own_notes("%", pair))]
                if s1 == s2:
                    lists_.append((f"{a} and {b} {s1}", both))
                for (one, x), (two, y), joiner in product(singles, lists_, (", ", " ")):
                    yield one + joiner + two, {alone: s0, **x, **y}
                    yield two + joiner + one, {alone: s0, **x, **y}


def cases() -> dict:
    """{sentence: what it states}. A sentence that can be built two ways with two truths is
    ambiguous ("ER-/PR-positive": a sign on ER, or a hyphen left hanging): only what both
    truths state stands, and the rest must not be read."""
    out: dict = {}
    for text, truth in chain(single(), unstated(), noted(), labelled(), several(), lists(),
                             mixed()):
        seen = out.setdefault(text, truth)
        if seen != truth:
            out[text] = {k: v for k, v in seen.items() if truth.get(k) == v}
    return out


def test_a_receptor_fact_that_is_read_is_the_stated_one():
    known = cases()
    assert len(known) > 5000 and list(known) == list(cases())  # enumerated, in the same order
    bad = [w for text, truth in known.items() for w in wrong(text, truth)]
    assert not bad, tally(bad, len(known))


# the sentences the re-review of round 3 quoted, each with what it states
FOUND = [
    ("ER/PR/HER2: positive (3+)/positive (2+)/negative (0).",
     {"er": POS, "pr": POS, "her2": NEG, "ihc": "0"}),
    ("ER/PR/HER2: positive (3+)/positive/equivocal (2+).",
     {"er": POS, "pr": POS, "her2": "equivocal", "ihc": "2+"}),
    ("ER/PR/HER2 positive (3+)/negative", {}),  # two values for three names: nobody's
    ("ER/PR/HER2: +(95%)/+(80%)/-(0).",
     {"er": POS, "pr": POS, "her2": NEG, "er%": "95%", "pr%": "80%", "ihc": "0"}),
    ("ER, PR, HER2: + (90%), + (70%), - (0).",
     {"er": POS, "pr": POS, "her2": NEG, "er%": "90%", "pr%": "70%", "ihc": "0"}),
    ("ER/PR/HER2: + (95%)/+ (80%)/- (FISH not amplified).",
     {"er": POS, "pr": POS, "her2": NEG, "er%": "95%", "pr%": "80%", "ish": "not amplified"}),
    ("ER/PR/HER2: - (0%)/- (0%)/+ (FISH amplified).",
     {"er": NEG, "pr": NEG, "her2": POS, "er%": "0%", "pr%": "0%", "ish": "amplified"}),
    ("Estrogen receptor -\nPositive", {"er": POS}),
    ("ER -\nPositive (90%)", {"er": POS, "er%": "90%"}),
    ("Estrogen Receptor -\nPOSITIVE", {"er": POS}),
    ("ER-\npending", {}), ("ER -\npending", {}), ("ER-\nnot performed", {}),
    ("ER-\n95%", {"er%": "95%"}), ("ER -\n95% positive", {"er": POS, "er%": "95%"}),
    ("ER-\n  positive", {"er": POS}), ("ER-\npositive", {"er": POS}),
    ("ER-\r\npositive", {"er": POS}),
    ("ER <=1%", {}), ("ER >=90%", {}), ("ER >/= 90%", {}),
    ("ER +/– (weak)", {}), ("ER +/− (weak)", {}),
    ("ER and PR positive, negative for HER2.", {"er": POS, "pr": POS, "her2": NEG}),
    ("ER/PR positive, negative for HER2.", {"er": POS, "pr": POS, "her2": NEG}),
    ("ER, PR positive, negative for HER2.", {"er": POS, "pr": POS, "her2": NEG}),
    ("HER2 negative, positive control 3+", {"her2": NEG}),
    ("ER: positive control 100%, tumor negative (0%)", {"er": NEG, "er%": "0%"}),
    # the line ends of round 3: a sign before a label, or a broken compound
    ("ER-\nPositive lymph nodes: 2/10.", {"er": NEG}),
    ("HER2-\nPositive nodes: 3 of 12.", {"her2": NEG}),
    ("Receptors: PR-\nPositive margin: anterior.", {"pr": NEG}),
    ("The tumor is ER-\npositive and PR-\nnegative.", {"er": POS, "pr": NEG}),
]


def test_the_sentences_the_re_review_found_read_the_stated_value_or_nothing():
    bad = [w for text, truth in FOUND for w in wrong(text, truth)]
    assert not bad, tally(bad, len(FOUND))


# ------------------------------------------------------------------------- amended reports
# a clause that holds one statement ({s}), and whether it says the report was amended
ALONE = (("{s}.", False), ("Addendum: {s}.", True), ("Amended report: {s}.", True),
         ("Corrected: {s}.", True), ("Revised diagnosis: {s}.", True),
         ("{s} was reported in error.", True), ("Previously reported: {s}.", False),
         ("Originally reported as {s}.", False))
# the same with one of the words previous, prior, earlier, original ({e})
WORDED = (("The {e} result: {s}.", False), ("Addendum: the {e} result, {s}, stands.", True),
          ("Amended report: {s} on the {e} specimen.", True),
          ("Corrected: {e} {s} is the final result.", True),
          ("Revised: {s} ({e} result).", True), ("The {e} result of {s} was in error.", True),
          ("Previously reported on the {e} biopsy: {s}.", False),
          ("Originally reported as {s} on the {e} biopsy.", False))
EARLIER = ("previous", "prior", "earlier", "original")
# the three reports the re-review of round 3 quoted
RETRACTED = (
    ("ER", "Addendum: ER positive was reported in error; the original result, ER negative, "
           "stands.", True),
    ("HER2", "Corrected: HER2 positive was in error; earlier HER2 negative (1+) is the final "
             "result.", True),
    ("ER", "Original diagnosis: ER positive. Revised diagnosis: ER negative.", True))


def amended():
    """(receptor, report, whether it says it was amended): two or three statements of one
    receptor's status with different values, in every order, each alone or in a clause that
    says addendum, amended, corrected, revised, in error, previously or originally reported,
    with and without the words previous, prior, earlier and original."""
    yield from RETRACTED
    for name in ("ER", "PR", "HER2"):
        plain = {v: [(c.format(s=f"{name} {v}"), a) for c, a in ALONE] for v in (POS, NEG)}
        every = {v: plain[v] + [(c.format(s=f"{name} {v}", e=e), a)
                                for c, a in WORDED for e in EARLIER] for v in plain}
        pool = every if name == "ER" else plain
        for first, second in ((POS, NEG), (NEG, POS)):
            for (x, a), (y, b) in product(pool[first], pool[second]):
                yield name, f"{x} {y}", a or b
        for values in product((POS, NEG), repeat=3):
            if name == "ER" and len(set(values)) == 2:  # three statements, six of the clauses
                for parts in product(*([plain[v][i] for i in (0, 1, 3, 5, 6, 7)]
                                       for v in values)):
                    yield name, " ".join(c for c, _ in parts), any(a for _, a in parts)


def test_a_report_that_states_two_values_never_gives_one_alone():
    """Both values are read and ``documents.within`` shows them, or nothing is read."""
    bad, total = [], 0
    one = add_version(new_file("P-0001", "x", "breast", now=NOW), [Entry(
        kind="pathology", name="report", date="2026-01-12", workbench="documents",
        details={"doc_type": "report", "text": "", "facts": []})], "v", now=NOW)
    for name, text, says_amended in amended():
        total += 1
        found, aside = facts.read(text, "breast")
        values = {f["value"] for f in found if f["name"] == name}
        if len(values) == 1:
            bad.append((text, name, values.pop(), "two values"))
        elif values:
            details = {"doc_type": "report", "text": text, "facts": found, "set_aside": aside}
            file = replace(one, entries=(replace(one.entries[0], details=details),))
            shown = [w for w in documents.within(file) if w["name"] == name]
            if (len(shown) != 1 or {v["value"] for v in shown[0]["values"]} != values
                    or shown[0]["amended"] != says_amended):
                bad.append((text, name, shown, "both values, amended as the report says"))
    assert total > 3000 and not bad, tally(bad, total)


# a value the report takes back, with no other value of that receptor it could be read beside
TAKEN_BACK = ("{s} was reported in error.", "Addendum: {s} was reported in error.",
              "{s} was reported in error; the correct result is {o}.",
              "Corrected: {s} was in error. The result is {o}.",
              "The previous result of {s} was in error.", "{s} (reported in error).",
              "Amended report. {s} was reported in error\nand is withdrawn.")


def test_a_value_the_report_takes_back_is_never_read_alone():
    bad, total = [], 0
    for name, (value, other), form in product(("ER", "PR", "HER2"), ((POS, NEG), (NEG, POS)),
                                              TAKEN_BACK):
        total += 1
        text = form.format(s=f"{name} {value}", o=other)
        bad += [(text, name, f["value"], None) for f in facts.find(text, "breast")
                if f["name"] == name]
    assert not bad, tally(bad, total)


# ------------------------------------------------------------------------------ laterality
# phrases that state the disease's side ({s}), and phrases about something else: a procedure,
# an imaging study, a prophylactic operation, screening, risk
DISEASE = ("{S} breast carcinoma.", "{S} breast cancer.", "Laterality: {s}.",
           "{S} breast invasive ductal carcinoma.", "Invasive ductal carcinoma of the {s} breast.",
           "Specimen: {s} breast, core needle biopsy.", "{S} breast, core biopsy.",
           "Breast, {s}, lumpectomy: invasive ductal carcinoma.")
BILATERAL = ("Bilateral breast carcinoma.", "Bilateral invasive ductal carcinoma.",
             "Laterality: bilateral.", "Bilateral breast cancer.", "Bilateral disease.",
             "Bilateral tumors.", "Bilateral malignancy.")
OTHER = ("{S} mastectomy.", "{S} breast reduction.", "{S} breast reconstruction.",
         "{S} breast lumpectomy scar.", "{S} breast MRI.", "MRI of the {s} breast.",
         "{S} breast ultrasound.", "{S} diagnostic mammogram.", "Prophylactic {s} mastectomy.",
         "Prophylactic {s} breast mastectomy.", "Risk-reducing {s} mastectomy.",
         "Specimen: {s} breast, prophylactic mastectomy.", "{S} breast cancer screening.",
         "{S} breast screening mammogram.", "Screening of the {s} breast.",
         "{S} breast cancer risk assessment.", "{S} breast cancer risk.",
         "{S} tumor-free margins.", "{S} breast, prophylactic mastectomy.",
         "{S} breast, reduction mammoplasty.", "{S} breast, screening mammogram.",
         "{S} breast: no palpable mass.")


def sides():
    """(text, the side it states or None)."""
    stated = [(p.format(S=s.capitalize(), s=s), s) for p in DISEASE for s in ("left", "right")]
    stated += [(p, "bilateral") for p in BILATERAL]
    other = [(p.format(S=s.capitalize(), s=s), s) for p in OTHER
             for s in ("left", "right", "bilateral")]
    yield from stated
    yield from ((text, None) for text, _ in other)
    for (a, side), (b, word) in product(stated, other):
        if side != word:  # the other phrase names another side: only the disease's is read
            yield f"{a} {b}", side
            yield f"{b} {a}", side


def test_a_side_is_read_only_where_the_disease_side_is_stated():
    bad, total = [], 0
    for text, side in sides():
        total += 1
        bad += [(text, "Laterality", f["value"], side) for f in facts.find(text, "breast")
                if f["name"] == "Laterality" and f["value"] != side]
    assert total > 500 and not bad, tally(bad, total)


# ---------------------------------------------------------------------------------- bounds
BOUNDS = [s + e + gap for s in "<>≤≥" for e in ("", "=", "/=") for gap in ("", " ")] + [
    "less than ", "greater than ", "more than ", "at least ", "at most ", "up to ", "over ",
    "under ", "below ", "above ", "less than or equal to ", "greater than or equal to "]
BOUNDED = (("ER {b}{n}%", "ER %"), ("ER positive ({b}{n}%)", "ER %"), ("PR: {b}{n}%", "PR %"),
           ("Ki-67 {b}{n}%", "Ki-67"), ("Ki-67: {b}{n}%", "Ki-67"),
           ("Tumor size: {b}{n} cm", "Tumor size"), ("Tumor size {b}{n} mm", "Tumor size"),
           ("Closest margin: {b}{n} mm", "Closest margin"))


def test_a_number_after_a_bound_is_never_a_value():
    bad, total = [], 0
    for (form, name), b, n in product(BOUNDED, BOUNDS, ("1", "10", "90")):
        total += 1
        text = form.format(b=b, n=n)
        bad += [(text, name, f["value"], None) for f in facts.find(text, "breast")
                if f["name"] == name]
    assert not bad, tally(bad, total)
