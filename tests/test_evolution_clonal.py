"""Clonal order and cancer cell fractions (model inferences), against hand-computed values. The
calls are made up, not a patient's."""

from __future__ import annotations

import time

import pytest

from tests.test_workbench_evolution import NOW, make, rx, seq
from tumorkit import dna
from tumorkit.model import INFERENCE, add_version
from tumorkit.workbench import ctdna
from tumorkit.workbench import evolution as ev

CALLS = [  # MuFFLe++ tests/test_evolution.py test_vaf_ordering_on_synthetic_calls
    {"variant": "GENE1 A1B", "alt": 400, "depth": 1000, "copies": 2.0},  # 0.40
    {"variant": "GENE2 C2D", "alt": 200, "depth": 1000, "copies": 2.0},  # 0.20
    {"variant": "GENE3 E3F", "alt": 190, "depth": 1000, "copies": 2.0},  # 0.19
    {"variant": "GENE4 G4H", "alt": 60, "depth": 1000, "copies": 2.0},   # 0.06
    {"variant": "GENE5 I5J", "alt": 100, "depth": 1000, "copies": 4.0},  # 0.10, 4 copies
]


def test_the_wilson_interval_by_hand():
    lo, hi = dna.wilson(50, 100)  # p 0.5, z 1.96: 0.5 +- 1.96 * sqrt(0.25/100 + 3.8416/40000)
    assert lo == pytest.approx(0.4038, abs=5e-4) and hi == pytest.approx(0.5962, abs=5e-4)
    assert dna.wilson(0, 0) == (0.0, 1.0) and dna.wilson(5, 3) is None


def test_order_from_allele_fractions_without_purity():
    out = ev.clonal(CALLS)
    assert out["evidence"] == INFERENCE and out["purity"] is None
    assert [v["variant"] for v in out["variants"]][:2] == ["GENE1 A1B", "GENE2 C2D"]
    rel = {(p["a"], p["b"]): p for p in out["pairs"]}
    assert rel[("GENE1 A1B", "GENE2 C2D")]["relation"] == "nested"  # 2 x (0.37 + 0.18) > 1
    assert rel[("GENE2 C2D", "GENE3 E3F")]["relation"] == "indistinguishable"
    assert rel[("GENE2 C2D", "GENE4 G4H")]["relation"] == "ordered, nesting open"
    assert "separate subclones" in rel[("GENE2 C2D", "GENE4 G4H")]["alternatives"]
    assert rel[("GENE1 A1B", "GENE5 I5J")]["relation"] == "copy number differs"
    linear = out["orderings"][0]
    assert linear.index("GENE1 A1B") < linear.index("GENE2 C2D = GENE3 E3F")
    assert any(o.startswith("Branching possible: GENE2 C2D and GENE4 G4H")
               for o in out["orderings"])
    assert any(o.startswith("Either order: GENE1 A1B and GENE5 I5J") for o in out["orderings"])
    assert "only lower bounds" in out["assumptions"]


def test_cell_fractions_with_purity_by_hand():
    # CCF = vaf x (p x n + 2 x (1 - p)) / p; p 0.6, n 2: vaf x 2 / 0.6
    out = ev.clonal([{"variant": "A p.X1Y", "alt": 250, "depth": 1000, "copies": 2},
                     {"variant": "B p.X2Y", "alt": 240, "depth": 1000, "copies": 2},
                     {"variant": "C p.X3Y", "alt": 80, "depth": 1000, "copies": 4}], purity=0.6)
    v = {x["variant"]: x for x in out["variants"]}
    assert v["A p.X1Y"]["ccf"] == pytest.approx(0.25 * 2 / 0.6)  # 0.8333
    lo, hi = dna.wilson(250, 1000)
    assert v["A p.X1Y"]["ccf_low"] == pytest.approx(lo * 2 / 0.6)
    assert v["A p.X1Y"]["ccf_high"] == pytest.approx(hi * 2 / 0.6)
    assert v["C p.X3Y"]["ccf"] == pytest.approx(0.08 * (0.6 * 4 + 0.8) / 0.6)  # 0.4267
    rel = {(p["a"], p["b"]): p["relation"] for p in out["pairs"]}
    assert rel[("A p.X1Y", "B p.X2Y")] == "indistinguishable"  # 0.83 vs 0.80, overlapping
    assert rel[("A p.X1Y", "C p.X3Y")] == "nested"  # lower bounds 0.747 + 0.344 > 1
    assert v["A p.X1Y"]["ccf_low"] + v["C p.X3Y"]["ccf_low"] == pytest.approx(1.09, abs=0.01)
    assert "copy number differs" not in rel.values()  # with purity, copies are in the fraction
    assert out["orderings"][0].startswith("Linear, by cell fraction")


def test_a_cell_fraction_above_one_is_kept_and_breaks_the_one_copy_assumption():
    out = ev.clonal([{"variant": "A", "alt": 600, "depth": 1000, "copies": 2},
                     {"variant": "B", "alt": 100, "depth": 1000, "copies": 2}], purity=0.5)
    assert out["variants"][0]["ccf"] == pytest.approx(2.4)  # not capped: an input is off
    assert out["pairs"][0]["relation"] == "ordered, nesting open"
    assert "one-copy assumption" in out["pairs"][0]["why"]


def test_what_is_missing_is_said_and_odd_input_never_raises():
    out = ev.clonal([{"variant": "A", "alt": 10, "depth": 100, "copies": None},
                     {"variant": "B", "alt": None, "depth": 100, "copies": 2},
                     {"variant": "C", "alt": 7, "depth": 5, "copies": 2},
                     None, "x", {"alt": True, "depth": 100, "copies": 2}])
    assert out["variants"] == [] and out["orderings"] == []
    assert [m["why"] for m in out["missing"]] == [
        "copies at the gene not stated", "read counts not stated", "read counts not stated",
        "not a variant", "not a variant", "read counts not stated"]
    assert out["missing"][-1]["variant"] == "unnamed"
    assert ev.clonal("nonsense")["variants"] == [] and ev.clonal([], purity=0)["purity"] is None


def test_clonal_order_of_a_sample_needs_purity_and_copies():
    variants = [("PIK3CA", "p.H1047R", 250, 1000), ("TP53", "p.R175H", 60, 1000)]
    cn = [{"gene": "PIK3CA", "copies": 2.0, "call": 0}, {"gene": "TP53", "copies": 4.0,
                                                          "call": 1}]
    none = make(seq("2025-06-01", *variants, copy_number=cn))
    c = ev.clonal_of(none, none.entries[0])
    assert c["status"].startswith("not computed: purity not stated")
    assert not [x for x in ev.findings(none) if x.key.startswith("evo:clonal:")]
    f = make(seq("2025-06-01", *variants, copy_number=cn, purity=0.6))
    c = ev.clonal_of(f, f.entries[0])
    assert c["status"] == "computed" and c["purity_from"] == "this entry"
    finding = next(x for x in ev.findings(f) if x.key == f"evo:clonal:{f.entries[0].id}")
    assert finding.evidence == INFERENCE and "purity 0.60" in finding.text
    assert "one copy of its gene" in finding.detail["assumptions"]
    no_copies = make(seq("2025-06-01", *variants, purity=0.6))
    c = ev.clonal_of(no_copies, no_copies.entries[0])
    assert c["status"].startswith("not computed: fewer than two")
    assert {m["why"] for m in c["missing"]} == {"copies at the gene not stated"}


def test_purity_and_copies_from_the_copy_number_test_of_the_same_sample_and_date():
    f = make(seq("2025-06-01", ("PIK3CA", "p.H1047R", 250, 1000), ("TP53", "p.R175H", 60, 1000)),
             seq("2025-06-01", copy_number=[{"gene": "PIK3CA", "copies": 2.0, "call": 0},
                                            {"gene": "TP53", "copies": 2.0, "call": 0}],
                 purity=0.5, estimates_source="synthetic caller"))
    c = ev.clonal_of(f, f.entries[0])
    assert c["status"] == "computed" and c["copies_from"] == f.entries[1].id
    assert c["purity_from"].startswith(f"copy-number entry {f.entries[1].id}")


def test_a_plasma_sample_has_no_clonal_order_or_cell_fraction():
    f = make(seq("2025-06-01", ("ESR1", "p.Y537S", 20, 1000), ("TP53", "p.R175H", 30, 1000),
                 sample="P1", sample_type="plasma", tumor_fraction=0.1, detection_limit=0.005))
    assert ev.clonal_of(f, f.entries[0])["status"].startswith("not computed: a plasma sample")
    p = ev.dynamics(f)[0]["points"][0]
    assert p["ccf"] is None and p["ccf_why"] == ev.PLASMA


def test_dynamics_across_tissue_and_plasma():
    cn = [{"gene": "ESR1", "copies": 2.0, "call": 0}]
    f = make(rx("letrozole", "2025-01-10"),
             seq("2025-02-01", ("ESR1", "p.Y537S", 100, 1000), copy_number=cn, purity=0.5),
             seq("2025-06-01", ("ESR1", "p.Y537S", 30, 1000), sample="P1",
                 sample_type="plasma", detection_limit=0.005),
             seq("2025-09-01", ("ESR1", "p.Y537S", 200, 1000), sample="S2", purity=0.8))
    row = next(r for r in ev.dynamics(f) if r["gene"] == "ESR1")
    first, plasma, last = row["points"]
    assert first["ccf"] == pytest.approx(0.1 * (0.5 * 2 + 1.0) / 0.5)  # 0.4
    assert plasma["sample_type"] == "plasma" and plasma["ccf"] is None
    assert last["ccf"] is None and "copies at the gene not stated" in last["ccf_why"]
    series = {r["entry_id"]: r for r in ctdna.series(f)}
    assert plasma["call"] == series[plasma["entry_id"]]["call"]  # the ctDNA page's call
    finding = next(x for x in ev.findings(f) if x.key == "evo:ccf:ESR1:p.Y537S")
    assert finding.evidence == INFERENCE and finding.detail["value"] == pytest.approx(0.4)


def test_a_plasma_draw_with_no_stated_limit_is_never_not_detected():
    f = make(seq("2025-06-01", ("ESR1", "p.Y537S", 30, 1000), sample="P1",
                 sample_type="plasma", detection_limit=0.005),
             seq("2025-09-01", sample="P2", sample_type="plasma",
                 tracked=[{"gene": "ESR1", "change": "p.Y537S"}]))
    row = next(r for r in ev.dynamics(f) if r["gene"] == "ESR1")
    calls = [p["call"] for p in row["points"]]
    assert calls[1] == ctdna.NOT_FOUND and "not detected" not in calls
    assert row["points"][1]["informative"] is False


def test_an_undated_plasma_draw_is_left_out_as_ctdna_leaves_it_out():
    f = make(seq(None, ("ESR1", "p.Y537S", 30, 1000), sample="P0", sample_type="plasma"))
    assert ev.dynamics(f) == [] and ctdna.series(f) == []


def test_the_file_at_an_earlier_version():
    f = make(seq("2025-02-01", ("TP53", "p.R175H", 100, 1000)))
    f = add_version(f, [seq("2025-09-01", ("TP53", "p.R175H", 150, 1000), sample="S2")],
                    "second sample", now=NOW)
    assert len(ev.dynamics(f)[0]["points"]) == 2 and len(ev.dynamics(f.at(2))[0]["points"]) == 1


def test_five_thousand_variants_compare_pairs_among_the_highest_only():
    calls = [{"variant": f"G{i}", "alt": 10 + i % 400, "depth": 1000, "copies": 2}
             for i in range(5000)]
    t = time.perf_counter()
    out = ev.clonal(calls, purity=0.7)
    assert time.perf_counter() - t < 10
    n = ev.PAIR_LIMIT
    assert len(out["variants"]) == 5000 and len(out["pairs"]) == n * (n - 1) // 2
    assert out["notes"] == [f"pairs are compared among the {ev.PAIR_LIMIT} highest of 5000 "
                            "variants"]
    assert f"{5000 - n} lower variants not shown" in out["orderings"][0]
    assert len(out["orderings"][0]) < 2000  # the linear line holds the 30 shown, not 5,000
