"""The shared DNA helpers against hand-computed values (synthetic entries only)."""
import pytest

from tumorkit import dna
from tumorkit.model import MAX_READS, Entry, add_version, new_file

NOW = "2026-01-01T00:00:00+00:00"


def seq(day, sample_type=None, **details):
    d = {"variants": [], **details}
    if sample_type is not None:
        d["sample_type"] = sample_type
    return Entry(kind="sequencing", name=f"synthetic {day}", date=day, details=d)


def test_wilson_matches_the_hand_computed_interval():
    # 30 of 100, z 1.96: centre (0.3 + 1.96^2/200) / (1 + 1.96^2/100) = 0.307399; half-width
    # 1.96 x sqrt(0.0021 + 1.96^2/40000) / 1.038416 = 0.088452
    lo, hi = dna.wilson(30, 100)
    assert lo == pytest.approx(0.218947, abs=1e-5) and hi == pytest.approx(0.395851, abs=1e-5)
    lo, hi = dna.wilson(0, 10)  # centre = half-width = 0.19208 / 1.38416 = 0.138770
    assert lo == 0.0 and hi == pytest.approx(0.277540, abs=1e-5)
    assert dna.wilson(10, 10)[1] == 1.0 and dna.wilson(0, 0) == (0.0, 1.0)
    for alt, depth in ((11, 10), (-1, 10), (1.0, 10), (1, 10.0), (True, 10), (None, 10),
                       ("3", 10), (1, float("nan"))):
        assert dna.wilson(alt, depth) is None
    assert dna.wilson(3, 10, z=0) is None and dna.wilson(3, 10, z=float("inf")) is None
    assert dna.wilson(3, 10, z=1e200) is None  # z squared is not finite
    for big in (10**400, 10**308, 10**200, 10**160, MAX_READS + 1):  # beyond the contract's bound
        assert dna.wilson(1, big) is None and dna.wilson(big, big) is None, big
    assert dna.wilson(MAX_READS, MAX_READS) == pytest.approx((1.0, 1.0), abs=1e-8)
    lo, hi = dna.wilson(1, MAX_READS)
    assert 0 < lo < 1e-9 < hi < 1e-8


def test_ccf_matches_the_formula_and_its_worked_examples():
    # research note 2.6: diploid heterozygous, purity 0.5, VAF 0.25 -> 2 x 0.25 / 0.5 = 1.0;
    # copies 4, multiplicity 2, purity 0.8, VAF 0.4 -> 0.4 x (3.2 + 0.4) / (0.8 x 2) = 0.9
    assert dna.ccf(0.25, 0.5, 2) == pytest.approx(1.0)
    assert dna.ccf(0.4, 0.8, 4, multiplicity=2) == pytest.approx(0.9)
    assert dna.ccf(0.45, 0.5, 2) == pytest.approx(1.8)  # not capped: purity or copies are off
    assert dna.ccf(0.0, 1, 2) == 0.0
    assert dna.ccf(0.2, 0, 2) is None and dna.ccf(0.2, 0.0, 2) is None  # no division by zero
    assert dna.clonal_range(0, 2) is None and dna.clonal_range(0.0, 2) is None
    for args in ((1.2, 0.5, 2), (-0.1, 0.5, 2), (0.2, 0, 2), (0.2, 1.1, 2), (0.2, 0.5, 0),
                 (0.2, 0.5, float("inf")), (float("nan"), 0.5, 2), ("0.2", 0.5, 2),
                 (0.2, None, 2)):
        assert dna.ccf(*args) is None, args
    for m in (0, 3, 1.0, True, None):
        assert dna.ccf(0.2, 0.5, 2, multiplicity=m) is None, m


def test_clonal_range_runs_from_one_mutant_copy_to_all():
    # purity 0.5, 2 copies: denominator 0.5 x 2 + 2 x 0.5 = 2 -> (0.25, 0.5)
    assert dna.clonal_range(0.5, 2) == pytest.approx((0.25, 0.5))
    assert dna.clonal_range(1, 4) == pytest.approx((0.25, 1.0))
    for purity, copies in ((None, 2), (0.5, None), (0, 2), (1.5, 2), (0.5, 0.5),
                           (float("nan"), 2), (0.5, float("inf"))):
        assert dna.clonal_range(purity, copies) is None


def test_sample_type_is_never_guessed():
    assert dna.sample_type(seq("2026-01-05", "plasma")) == "plasma"
    assert dna.sample_type(seq("2026-01-05")) == ""            # not stated, not tissue
    assert dna.sample_type(seq("2026-01-05", "")) == ""
    assert dna.sample_type(Entry(kind="sequencing", name="x", details={"sample_type": ["x"]})) == ""
    assert dna.sample_type(None) == "" and dna.sample_type(object()) == ""


def test_samples_are_in_date_order_and_filtered_by_type():
    entries = [seq("2026-03-01", "plasma"), seq("2026-01-05", "tissue"), seq("2026-02-01"),
               Entry(kind="lab", name="CEA", date="2026-01-01",
                     details={"analyte": "CEA", "value": 3.0, "unit": "ng/mL"}),
               seq("2026-04-01", "other")]
    f = add_version(new_file("P-1", "Synthetic", "breast", now=NOW), entries, "v", now=NOW)
    dates = [e.date for e in dna.samples(f)]
    assert dates == ["2026-01-05", "2026-02-01", "2026-03-01", "2026-04-01"]
    assert [e.date for e in dna.samples(f, ("tissue", ""))] == ["2026-01-05", "2026-02-01"]
    assert [e.date for e in dna.samples(f, ["plasma"])] == ["2026-03-01"]
    assert [e.date for e in dna.samples(f, "plasma")] == ["2026-03-01"]  # one type as a string
    assert [e.date for e in dna.samples(f, "")] == ["2026-02-01"]
    g = add_version(f, withdraw=[dna.samples(f, ["plasma"])[0].id], event="wrong", now=NOW)
    assert dna.samples(g, ["plasma"]) == []


def test_a_copy_number_test_is_told_from_a_variant_test_that_found_nothing():
    cn = [{"gene": "ERBB2", "copies": 8.0}]
    assert dna.is_copy_number(seq("2026-01-05", copy_number=cn))
    assert dna.is_copy_number(seq("2026-01-05", segments=[{"chrom": "1", "start": 1, "end": 5,
                                                           "log2": 0.2}]))
    assert not dna.is_copy_number(seq("2026-01-05"))                    # found nothing
    assert not dna.is_copy_number(seq("2026-01-05", copy_number=[]))
    with_variant = Entry(kind="sequencing", name="x", details={
        "variants": [{"gene": "PIK3CA", "change": "p.H1047R"}], "copy_number": cn})
    assert not dna.is_copy_number(with_variant)
    assert not dna.is_copy_number(Entry(kind="lab", name="x", details={"copy_number": cn}))
    assert not dna.is_copy_number(None)
