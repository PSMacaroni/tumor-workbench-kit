"""Copy number that never vanishes: small synthetic files, enumerated with itertools (never
drawn at random), each checked against one invariant.

Every called copy-number change an active entry holds (a call of -2, -1, 1 or 2 on a gene) is
said where a clinician reads: in a finding, in the pathway map's row for the gene, and in the
search answers for the gene and for the call's word. Nothing says that gene is not altered or
not measured, or that no gene is amplified or deleted. Every finding key and every alert key is
unique. Saying more than one result is always acceptable; saying none never is.

Three clauses follow from the same rule: an amplification or deep deletion held by the latest
tests that call a gene of interest raises an alert; a gene a test measured without a call is
never said to be unaltered or unmeasured; and nothing rests on a withdrawn test.

A file holds one to three copy-number tests over ERBB2 (a gene of interest: it is on the breast
pathway map) and GENEX and GENEY (not genes of interest). The generator knows what each test
holds, so the truth never comes from the code under test.
"""

import re
from itertools import product

import pytest

from tumorkit.model import Entry, add_version, new_file
from tumorkit.workbench import genome, sequencing

NOW = "2026-01-01T00:00:00+00:00"
D1, D2 = "2026-01-01", "2026-03-01"
U = "copies, no call"                 # a test that measured the gene and did not call it
STATES = (None, -2, -1, 0, 1, 2, U)   # None: the test does not carry the gene
CHANGES = (-2, -1, 1, 2)
COPIES = {-2: 0, -1: 1, 0: 2, 1: 3, 2: 8}
RULED = {-2: 0, -1: 1, 0: 2, 1: 3, 2: 5}  # the copies the kit's rule calls so at a ploidy of 2
ASK = {2: "amplified", -2: "deleted", 1: "gain", -1: "loss"}  # the search word for each call
GENES = ("ERBB2", "GENEX", "GENEY")
NAMED = re.compile(rf"\b({'|'.join(GENES)})\b")
NEVER = re.compile(r"not altered|no copy-number change|(?<!mutations )not measured|no gene is |"
                   r"no gene-level copy number|is not a variant")


def row(gene, state, k, ruled) -> dict:
    """One gene's row in test number ``k``. ERBB2's copies differ between two tests that call a
    gain or an amplification (8 and 9 copies, both amplification), GENEX has a call alone (as a
    discrete-call file gives it) and GENEY the same copies in every test."""
    if state == U:
        return {"gene": gene, "copies": 9 + k}
    if ruled:
        return {"gene": gene, "copies": RULED[state]}
    copies = {"ERBB2": COPIES[state] + (k if state > 0 else 0), "GENEY": COPIES[state]}.get(gene)
    return {"gene": gene, "call": state} | ({} if copies is None else {"copies": copies})


def case(tests, mutated=None, carried=False, withdraw=None, ruled=False) -> dict:
    """A file of copy-number tests ``[(date, sample, {gene: state})]`` with what its active
    tests hold. ``mutated``: that gene also has a variant, in a test of its own or
    (``carried``) in the first copy-number test. ``withdraw``: the number of the test a later
    version withdraws. ``ruled``: the tests state copies and a ploidy of 2, and the kit's rule
    makes the calls."""
    variant = [{"gene": mutated, "change": "p.V777L", "consequence": "missense_variant",
                "vaf": 0.3, "alt": 30, "depth": 100}] if mutated else []
    common = {"assay": "synthetic", "panel": None, "rejected": 0}
    entries = [Entry(kind="sequencing", name=sample, date=day, workbench="sequencing", details={
        **common, "sample": sample, "variants": variant if carried and k == 0 else [],
        "copy_number": [row(g, s, k, ruled) for g, s in genes.items() if s is not None],
        **({"ploidy": 2.0} if ruled else {})}) for k, (day, sample, genes) in enumerate(tests)]
    if mutated and not carried:
        entries.append(Entry(kind="sequencing", name="S1", date=D1, workbench="sequencing",
                             details={**common, "sample": "S1", "variants": variant}))
    f = add_version(new_file("SYN-CN", "Synthetic copy number", "breast", kind="synthetic",
                             now=NOW), entries, "tests", now=NOW)
    gone = None if withdraw is None else f"e{withdraw + 1:04d}"
    if gone:
        f = add_version(f, withdraw=[gone], event="withdrawn", now=NOW)
    held = {g: [(day, genes[g]) for k, (day, _, genes) in enumerate(tests)
                if k != withdraw and genes.get(g) is not None] for g in GENES}
    label = " | ".join(
        f"e{k + 1:04d} {day or 'undated'} {sample}: " + ", ".join(
            f"{g} {s if s == U else genome.CALLS[s]}" for g, s in genes.items() if s is not None)
        for k, (day, sample, genes) in enumerate(tests))
    notes = [f"{mutated} mutated" + (" in e0001" if carried else "") if mutated else "",
             f"{gone} withdrawn" if gone else "", "calls by the rule" if ruled else ""]
    return {"file": f, "tests": held, "interest": {"ERBB2", mutated} - {None}, "gone": gone,
            "label": label + "".join(f" [{n}]" for n in notes if n)}


def standing(tests) -> set:
    """The calls that stand for one gene: those of the tests that call it on the latest date,
    or of the undated tests when no dated test calls it."""
    called = [(day, s) for day, s in tests if s != U]
    last = max((day for day, _ in called if day), default=None)
    return {s for day, s in called if day == last}


def strings(x):
    """Every string in a nested answer, a dict's keys included."""
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield from strings(k)
            yield from strings(v)
    elif isinstance(x, (list, tuple)):
        for v in x:
            yield from strings(v)


def after(text: str, gene: str) -> list[str]:
    """What ``text`` says after each time it names the gene, up to the next gene it names."""
    parts = NAMED.split(text)
    return [said for name, said in zip(parts[1::2], parts[2::2], strict=True) if name == gene]


def says(text: str, gene: str, word: str) -> bool:
    """True when ``text`` names the gene and, before it names another gene, the call's word."""
    return any(re.search(rf"\b{word}\b", said) for said in after(text, gene))


def problems(c: dict) -> list[str]:
    """What the kit's answers about one file leave out or say wrongly; [] when the invariant
    holds."""
    f = c["file"]
    found, raised = sequencing.WORKBENCH.findings(f), sequencing.WORKBENCH.alerts(f)
    out = []
    for kind, keys in (("finding", [x.key for x in found]), ("alert", [a.key for a in raised])):
        out += [f"key: the {kind} key {k} is used twice"
                for k in sorted({k for k in keys if keys.count(k) > 1})]
    said = [" ".join([x.text, *strings(x.detail)]) for x in found]
    nodes = {n["gene"]: n for p in genome.pathway_map(f) for n in p["genes"]}
    for gene, tests in c["tests"].items():
        calls = {s for _, s in tests if s in CHANGES}
        if not calls and U not in [s for _, s in tests]:
            continue  # absent or neutral everywhere: nothing must be said
        answer = " ".join(strings(genome.search(f, gene)))
        node = nodes.get(gene, {})
        texts = [answer, str(node.get("status", "")), str(node.get("copy_number", ""))]
        texts += [part for text in said for part in after(text, gene)]
        out += [f"never: {gene} is said to be {m.group()!r}" for m in map(NEVER.search, texts) if m]
        for call in sorted(calls):
            word = genome.CALLS[call]
            if not any(says(text, gene, word) for text in said):
                out.append(f"finding: {gene} {word} is in no finding")
            if node and not re.search(rf"\b{word}\b", " ".join(strings(node))):
                out.append(f"pathway: {gene} {word} is not in the gene's row")
            if not re.search(rf"\b{word}\b", answer):
                out.append(f"search: {gene} {word} is not in the answer for {gene}")
            asked = " ".join(strings(genome.search(f, ASK[call])))
            if gene not in asked or NEVER.search(asked):
                out.append(f"search: {gene} {word} is not in the answer for {ASK[call]!r}")
        if gene in c["interest"]:
            out += [f"alert: {gene} {genome.CALLS[call]} raises no alert"
                    for call in sorted(standing(tests) & {2, -2})
                    if not any(says(a.what, gene, genome.CALLS[call]) for a in raised)]
    gone = c["gone"]
    if gone and (any(gone in x.entry_ids or re.search(rf"\b{gone}\b", x.text) for x in found)
                 or any(gone in a.opens or re.search(rf"\b{gone}\b", a.what) for a in raised)):
        out.append(f"withdrawn: something rests on {gone}")
    return out


def tally(bad: list, total: int) -> str:
    lines = [f"  {label}\n      " + "; ".join(what) for label, what in bad[:10]]
    return (f"{len(bad)} of {total} files lose a copy-number call or say it wrongly; the first "
            "ten:\n" + "\n".join(lines))


def check(cases, at_least: int) -> None:
    cases = list(cases)
    assert len(cases) >= at_least  # enumerated in full, not cut short
    bad = [(c["label"], what) for c in cases if (what := problems(c))]
    if bad:
        pytest.fail(tally(bad, len(cases)), pytrace=False)


# ------------------------------------------------------------------------------- the files
PAIRS = [p for p in product(STATES, repeat=2) if p != (None, None)]
# two tests: on one date in one sample and in two, in date order and against it, one undated,
# both undated
WHERE = (((D1, D1), "S1"), ((D1, D1), "S2"), ((D1, D2), "S1"), ((D2, D1), "S2"),
         ((D1, None), "S1"), ((None, None), "S2"))


def two(a, b, days=(D1, D1), second="S1", **how) -> dict:
    """Two tests: ERBB2 in state ``a`` then ``b``, and GENEX the other way round, so each test
    carries a gene and each gene meets every pair of states."""
    return case([(days[0], "S1", {"ERBB2": a, "GENEX": b}),
                 (days[1], second, {"ERBB2": b, "GENEX": a})], **how)


def one_test():
    """One test, dated or not: every state of ERBB2 with every state of GENEX."""
    for (a, b), day in product(PAIRS, (D1, None)):
        yield case([(day, "S1", {"ERBB2": a, "GENEX": b})])


def two_tests():
    """Every pair of states over every place of two tests."""
    for (a, b), (days, second) in product(PAIRS, WHERE):
        yield two(a, b, days, second)


def three_tests():
    """Three tests with different gene sets: all on one date, a tie before a later test, and a
    test before a tie. GENEX is in all three (the same, or differing); ERBB2 and GENEY are in
    any of them, amplified or lost."""
    for others, column, days in product(((2, 2, 2), (2, -2, 2)),
                                        product((None, 2, -1), repeat=3),
                                        ((D1, D1, D1), (D1, D1, D2), (D1, D2, D2))):
        yield case([(day, "S1", {"GENEX": x, "ERBB2": s, "GENEY": s})
                    for day, x, s in zip(days, others, column, strict=True)])


def a_mutated_gene():
    """The gene is mutated as well: ERBB2 in a test of its own, ERBB2 in the first copy-number
    test, and GENEX (which makes it a gene of interest)."""
    for (a, b), (gene, carried, days) in product(PAIRS, (("ERBB2", False, (D1, D1)),
                                                         ("ERBB2", True, (D1, D2)),
                                                         ("GENEX", False, (D1, D1)))):
        yield two(a, b, days, mutated=gene, carried=carried)


def a_withdrawn_test():
    """A withdrawn test between two active ones; it is the latest and calls both genes."""
    for (a, b), days in product(PAIRS, ((D1, D1), (D1, D2))):
        yield case([(days[0], "S1", {"ERBB2": a, "GENEX": b}),
                    (D2, "S2", {"ERBB2": 2, "GENEX": -2}),
                    (days[1], "S1", {"ERBB2": b, "GENEX": a})], withdraw=1)


def calls_by_the_rule():
    """The tests state copies and a ploidy, and the kit's rule makes each call."""
    for (a, b), days in product(PAIRS, ((D1, D1), (D1, D2))):
        if U not in (a, b):
            yield two(a, b, days, ruled=True)


def test_one_test_says_every_call_it_holds():
    check(one_test(), 96)


def test_two_tests_say_every_call_they_hold():
    check(two_tests(), 288)


def test_three_tests_say_every_call_and_keep_their_keys_apart():
    check(three_tests(), 162)


def test_a_mutated_gene_still_shows_its_copy_number():
    check(a_mutated_gene(), 144)


def test_a_withdrawn_test_hides_nothing_and_is_not_read():
    check(a_withdrawn_test(), 96)


def test_calls_made_by_the_rule_are_said_like_the_files_own():
    check(calls_by_the_rule(), 70)
