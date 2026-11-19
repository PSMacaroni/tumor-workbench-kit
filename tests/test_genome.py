from tumorkit.model import (
    HYPOTHESIS,
    INFERENCE,
    OBSERVED,
    PLACEHOLDER,
    Entry,
    add_version,
    new_file,
)
from tumorkit.workbench import genome

NOW = "2026-01-01T00:00:00+00:00"


def seq(name, day, variants=(), **details):
    return Entry(kind="sequencing", name=name, date=day, workbench="sequencing",
                 details={"sample": name, "assay": details.pop("assay", "panel"),
                          "panel": details.pop("panel", None), "variants": list(variants),
                          "rejected": 0, **details})


def var(gene, change, alt=None, depth=None):
    return {"gene": gene, "change": change, "consequence": "missense_variant",
            "vaf": round(alt / depth, 4) if alt is not None and depth else None,
            "alt": alt, "depth": depth}


def cn(gene, copies=None, call=None, chrom="", start=None):
    row = {"gene": gene, "copies": copies, "call": call, "chrom": chrom, "start": start}
    return {k: v for k, v in row.items() if v not in ("", None)}


def build(*entries, cancer="breast"):
    f = new_file("P-0001", "Example", cancer, now=NOW)
    return add_version(f, list(entries), "v", now=NOW) if entries else f


def evidence(source, ref, **details):
    return Entry(kind="evidence", name=f"{source} {ref}", workbench="evidence",
                 details={"source": source, "ref": ref, "statement": "synthetic item",
                          **details})


def big_table(**extra):
    """A gene-level table large enough for the median rule: 500 genes on 10 chromosomes, all at
    2 copies, plus ``extra`` genes as name: copies."""
    rows = [cn(f"G{i}", 2, chrom=str(i % 10 + 1), start=i + 1) for i in range(500)]
    return rows + [cn(g, c, chrom="17", start=9) for g, c in extra.items()]


def test_copy_number_calls_at_their_cutoffs():  # MuFFLe++'s own cases
    assert [genome.cn_call(c, 2) for c in (0, 1, 2, 3, 4, 5)] == [-2, -1, 0, 1, 2, 2]
    assert [genome.cn_call(c, 3) for c in (2, 3, 5, 6)] == [-1, 0, 1, 2]
    assert genome.cn_call(None, 2) is None and genome.cn_call(float("nan"), 2) is None
    assert genome.cn_call(2, None) is None and genome.cn_call(-1, 2) is None
    assert genome.cn_call(0, None) == -2  # 0 copies needs no ploidy
    assert genome.cn_call(True, 2) is None and genome.cn_call(2.4, 2.3) == 0  # both rounded
    assert genome.cn_call(0.4, 2) == -2  # rounds to 0
    assert genome.AMPLIFICATION.kind == genome.LOSS_GAIN.kind == PLACEHOLDER


def test_landscape_in_genome_order_the_files_call_wins_and_its_labels():
    e = seq("CN1", "2026-02-01", ploidy=2.0, copy_number=[
        cn("ERBB2", 8, chrom="17", start=39_687_914), cn("MYC", 3, chrom="8", start=127_735_434),
        cn("CDKN2A", 0, chrom="9", start=21_967_752), cn("TP53", 2, -1, chrom="chr17", start=7),
        cn("GENE_X", 2), cn("PTEN", 0.4, chrom="10", start=87_863_113)])
    rows = genome.landscape(build(e).active[0])
    assert [r["gene"] for r in rows] == ["MYC", "CDKN2A", "PTEN", "TP53", "ERBB2", "GENE_X"]
    by = {r["gene"]: r for r in rows}
    assert by["ERBB2"]["ploidy_from"] == "stated" and by["ERBB2"]["call_text"] == "amplification"
    assert by["ERBB2"]["evidence"] == INFERENCE and "placeholder" in genome.how(by["ERBB2"])
    assert by["TP53"]["call"] == -1 and by["TP53"]["evidence"] == OBSERVED  # the file's call
    assert by["TP53"]["chrom"] == "17" and genome.threshold(by["TP53"]) is None
    assert by["CDKN2A"]["evidence"] == OBSERVED and genome.how(by["CDKN2A"]).startswith("0 cop")
    assert by["PTEN"]["call"] == -2 and by["PTEN"]["evidence"] == INFERENCE
    assert "0.4 copies" in genome.how(by["PTEN"])  # the unrounded value in the text
    assert genome.threshold(by["ERBB2"]) is genome.AMPLIFICATION
    assert genome.threshold(by["MYC"]) is genome.LOSS_GAIN


def test_the_median_rule_needs_a_large_table_on_many_chromosomes():
    few = seq("CN", None, copy_number=[cn("ERBB2", 8, chrom="17"), cn("A", 2, chrom="1"),
                                       cn("B", 2, chrom="2")])
    assert genome.median_ploidy(few) is None and genome.ploidy_of(few) == (None, "not stated")
    assert genome.landscape(few)[0]["call"] is None
    assert "not stated" in genome.how(genome.landscape(few)[0])
    big = seq("CN", None, copy_number=big_table(ERBB2=8))
    assert genome.median_ploidy(big) == 2
    assert next(r for r in genome.landscape(big) if r["gene"] == "ERBB2")["call"] == 2
    one_chrom = seq("CN", None, copy_number=[cn(f"G{i}", 2, chrom="1") for i in range(600)])
    assert genome.median_ploidy(one_chrom) is None


def test_two_ploidy_estimates_that_disagree_are_flagged():
    same = seq("S", None, copy_number=big_table(), ploidy=2.3)
    assert genome.ploidy_check(same)["disagree"] is False
    off = genome.ploidy_check(seq("S", None, copy_number=big_table(), ploidy=4.1))
    assert off["disagree"] and "in doubt" in off["text"] and off["evidence"] == INFERENCE
    assert genome.ploidy_check(seq("S", None, copy_number=[cn("A", 2)], ploidy=2.0)) is None
    assert genome.ploidy_check(seq("S", None, ploidy=2.0)) is None


def test_burden_counts_protein_altering_calls_with_an_exact_interval():
    counts = {"records": 120, "passed": 76, "protein_altering": 30}
    exome = genome.burden(seq("T", None, assay="whole exome", counts=counts | {"filtered": True}))
    assert exome["measured"] and exome["territory_mb"] == genome.EXOME_MB == 38.0
    assert abs(exome["rate"] - 30 / 38) < 1e-9 and exome["territory_source"] is genome.EXOME_SOURCE
    assert exome["low"] < 30 / 38 < exome["high"]
    assert exome["evidence"] == {"count": OBSERVED, "rate": INFERENCE}
    assert "protein-altering calls passed the file's filter" in exome["text"]
    assert "per megabase of the stated territory" in exome["text"]
    assert "synonymous" in exome["reference"]["source"].cite
    assert "never applied" in exome["reference"]["source"].cite
    panel = genome.burden(seq("T", None, counts=counts, territory_mb=1.5))
    assert panel["territory_mb"] == 1.5 and panel["territory_source"] is None
    none = genome.burden(seq("T", None, counts=counts))
    assert none["rate"] is None and "not stated" in none["text"]
    assert genome.burden(seq("T", None))["measured"] is False
    assert genome.burden(seq("T", None, counts={"records": "x"}))["measured"] is False
    assert "does not record whether it was filtered" in none["text"]  # an older entry
    assert none["counted"] == genome.COUNTED[None] and none["filtered"] is None
    vcf = genome.burden(seq("T", None, counts=counts | {"filtered": True}))
    assert vcf["counted"] == "calls that passed the file's filter"
    maf = genome.burden(seq("T", None, counts=counts | {"filtered": False}))
    assert maf["counted"].startswith("every record in the file")


def test_the_exact_poisson_interval():  # Garwood intervals for 0, 1 and 10 events
    lo, hi = genome.poisson_interval(0)
    assert lo == 0 and abs(hi - 3.689) < 1e-3
    lo, hi = genome.poisson_interval(1)
    assert abs(lo - 0.0253) < 1e-3 and abs(hi - 5.572) < 1e-3
    lo, hi = genome.poisson_interval(10)
    assert abs(lo - 4.795) < 1e-3 and abs(hi - 18.39) < 1e-2
    assert genome.poisson_interval(-1) is None and genome.poisson_interval(1.5) is None


def test_allele_fractions_with_their_interval_and_the_clonal_range():  # MuFFLe++'s cases
    e = seq("T1", "2026-01-01", [var("A", "p.X1Y", 40, 100), var("B", "p.X2Y", 5, 200),
                                 var("C", "p.X3Y")],
            purity=0.5, copy_number=[cn("A", 2), cn("B", 2), cn("C", 2)])
    f = build(e)
    a, b, c = genome.allele_fractions(f, f.active[0])
    assert a["vaf"] == 0.4 and a["lo"] < 0.4 < a["hi"] and a["fit"] == "within the clonal range"
    assert a["clonal_range"] == (0.25, 0.5) and abs(a["ccf"] - 1.6) < 1e-9  # 2 x vaf / purity
    assert a["ccf_low"] < a["ccf"] < a["ccf_high"] and a["purity_from"] == "this entry"
    assert b["fit"].startswith("below the clonal range")
    assert c["vaf"] is None and c["fit"].startswith("not assessed") and c["ccf"] is None
    assert c["ccf_why"] == "no read counts"
    assert a["evidence"]["reads"] == OBSERVED and a["evidence"]["fit"] == INFERENCE
    plasma = seq("P1", None, [var("A", "p.X1Y", 4, 100)], sample_type="plasma")
    got = genome.allele_fractions(build(plasma), plasma)[0]
    assert "plasma" in got["fit"] and got["ccf"] is None and got["clonal_range"] is None


def test_copies_below_one_are_not_assessed_and_never_crash():
    for copies in (0, 0.5):
        e = seq("T1", None, [var("A", "p.X1Y", 40, 100)], purity=0.5,
                copy_number=[cn("A", copies)])
        a = genome.allele_fractions(build(e), e)[0]
        assert a["fit"] == "not assessed: fewer than 1 copy at the gene" and a["ccf"] is None


def test_purity_and_copies_come_from_the_same_sample_on_the_same_date():
    variants_entry = seq("T3", "2026-05-02", [var("A", "p.X1Y", 40, 100)])
    genes = seq("T3", "2026-05-02", copy_number=[cn("A", 2)], purity=0.5,
                estimates_source="ASCAT")
    other_day = seq("T3", "2026-06-02", copy_number=[cn("A", 4)], purity=0.9)
    f = build(variants_entry, genes, other_day)
    a = genome.allele_fractions(f, f.active[0])[0]
    assert a["copies"] == 2 and a["purity"] == 0.5 and a["fit"] == "within the clonal range"
    assert a["purity_from"] == "copy-number entry e0002 (ASCAT)" and a["copies_from"] == "e0002"
    seg = seq("T3", "2026-05-02", segments=[{"chrom": "1", "start": 1, "end": 9, "log2": 0.3}],
              purity=0.6)
    f2 = build(variants_entry, seg)
    b = genome.allele_fractions(f2, f2.active[0])[0]
    assert b["purity"] == 0.6 and b["copies"] is None and "segments give no copies" in b["note"]
    twice = build(variants_entry, genes, genes)
    c = genome.allele_fractions(twice, twice.active[0])[0]
    assert c["copies"] is None and "2 copy-number tests" in c["note"]
    alone = build(variants_entry)
    assert "no copy-number test" in genome.allele_fractions(alone, alone.active[0])[0]["note"]


def test_pathway_map_keeps_mutations_and_copy_number_apart():
    f = build(seq("T1", "2026-01-01", [var("PIK3CA", "p.H1047R", 30, 100)],
                  panel=["PIK3CA", "AKT1"]),
              seq("CN1", "2026-01-02", copy_number=[cn("ERBB2", call=2), cn("PTEN", call=-1),
                                                    cn("AKT1", call=0)]))
    paths = {p["pathway"]: p for p in genome.pathway_map(f)}
    pi3k = {n["gene"]: n for n in paths["PI3K / AKT / mTOR"]["genes"]}
    assert pi3k["PIK3CA"]["status"] == "mutated" and pi3k["PTEN"]["status"] == "loss"
    assert pi3k["AKT1"]["status"] == "not altered"   # on the panel and neutral copy number
    assert pi3k["PTEN"]["mutation"] == "not measured"
    assert pi3k["PTEN"]["copy_number"] == "loss (as the file calls it) in sample CN1"
    assert not pi3k["PTEN"]["open"] and paths["PI3K / AKT / mTOR"]["open"] == []
    assert pi3k["PIK3R1"]["status"] == "not measured"  # unknown, never normal
    assert paths["PI3K / AKT / mTOR"]["altered"] == ["PIK3CA (mutated)", "PTEN (loss)"]
    assert paths["HER2 / RTK"]["genes"][0]["status"] == "amplification"
    assert all(p["evidence"] == HYPOTHESIS for p in paths.values())
    assert all(s["pmid"] and s["says"] for p in paths.values() for s in p["sources"])
    assert genome.pathway_map(build(seq("T1", None, [var("PIK3CA", "p.H1047R")]),
                                    cancer="colorectal")) == []  # no row: silent


def test_a_null_panel_measures_only_the_genes_it_reported():
    f = build(seq("T1", None, [var("PIK3CA", "p.H1047R")], panel=None))
    nodes = {n["gene"]: n for p in genome.pathway_map(f) for n in p["genes"]}
    assert nodes["PIK3CA"]["status"] == "mutated"
    assert nodes["ERBB2"]["status"] == "not measured"
    assert nodes["AKT1"]["mutation"] == "not measured"
    panel = build(seq("T1", None, [var("PIK3CA", "p.H1047R")], panel=["PIK3CA", "ERBB2"]))
    nodes = {n["gene"]: n for p in genome.pathway_map(panel) for n in p["genes"]}
    assert nodes["ERBB2"]["status"] == "not mutated; copy number not measured"


def test_an_uncalled_copy_number_is_never_read_as_normal():
    cn_test = seq("CN1", None, copy_number=[cn("ERBB2", 9)])  # no ploidy, a small table
    for panel, tail in ((["ERBB2"], "; not mutated"), (None, "; mutations not measured")):
        f = build(seq("T1", None, [var("PIK3CA", "p.H1047R")], panel=panel), cn_test)
        her2 = next(p for p in genome.pathway_map(f) if p["pathway"] == "HER2 / RTK")
        node = her2["genes"][0]
        assert node["status"] == "measured, not called: e0002 (9 copies), undated" + tail
        assert node["open"] and node["statuses"] == [] and her2["open"] == ["ERBB2"]
        assert her2["altered"] == [] and "ERBB2" not in her2["unknown"]
        note = genome.search(f, "amplified")["note"]
        assert "no gene is amplified by a call" in note
        assert "1 gene measured and not called (ERBB2)" in note
        assert genome.search(f, "ERBB2")["genes"][0]["text"].startswith("measured, not called")


def test_a_test_with_no_call_never_replaces_a_called_result():
    amplified = seq("CN1", "2026-01-01", copy_number=[cn("ERBB2", 8, 2)])
    for day in ("2026-03-01", "2025-11-01", None):  # later, earlier, undated
        f = build(amplified, seq("CN1", day, copy_number=[cn("ERBB2", 9)]))
        got = genome.cn_results(f)["ERBB2"]
        assert got["call"] == 2 and got["entry_ids"] == ["e0001"] and got["copies"] == 8
        text = genome.cn_text(got)
        assert text.startswith("amplification (8 copies, as the file calls it) in sample CN1 on "
                               "2026-01-01; measured, not called: e0002 (9 copies)")
        assert [r["gene"] for r in genome.search(f, "amplified")["genes"]] == ["ERBB2"]
        her2 = next(p for p in genome.pathway_map(f) if p["pathway"] == "HER2 / RTK")
        assert her2["altered"] == [f"ERBB2 ({genome.cn_text(got, short=True)})"]
        assert her2["altered"][0].startswith("ERBB2 (amplification; measured, not called")


def test_a_later_called_result_stands_and_the_earlier_one_is_named():
    f = build(seq("CN1", "2026-01-01", copy_number=[cn("ERBB2", 0, -2)]),
              seq("CN1", "2026-03-01", copy_number=[cn("ERBB2", 2, 0)]))
    got = genome.cn_results(f)["ERBB2"]
    assert got["call"] == 0 and got["changes"] == [-2] and got["entry_ids"] == ["e0002"]
    text = ("neutral (2 copies, as the file calls it) in sample CN1 on 2026-03-01; earlier: "
            "e0001 deep deletion (0 copies) on 2026-01-01")
    assert genome.cn_text(got) == text
    node = next(p for p in genome.pathway_map(f) if p["pathway"] == "HER2 / RTK")["genes"][0]
    assert node["open"] and node["status"] == text + "; mutations not measured"  # not "not altered"
    assert genome.search(f, "deleted")["genes"][0]["text"] == text
    assert genome.search(f, "amplified")["note"] == "no gene is amplified by a call here"


def test_byars_approximation_above_the_exact_range():
    import time
    exact = genome.poisson_interval(2_000)
    approx = genome.byar_interval(2_000)
    assert all(abs(a - b) / b < 5e-4 for a, b in zip(exact, approx, strict=True))
    start = time.monotonic()
    lo, hi = genome.poisson_interval(10_000_000)
    assert time.monotonic() - start < 0.5 and lo < 10_000_000 < hi
    assert "Byar" in genome.interval_method(2_001) and "Garwood" in genome.interval_method(2_000)
    big = genome.burden(seq("T", None, territory_mb=30.0,
                            counts={"records": 10**7, "passed": 10**7, "protein_altering": 10**7}))
    assert "Byar" in big["text"] and big["low"] is not None


def test_tied_tests_that_differ_pick_none_and_give_each_call():
    a = seq("CN1", "2026-02-01", copy_number=[cn("ERBB2", 9, 2)])
    b = seq("CN1", "2026-02-01", copy_number=[cn("ERBB2", 1, -1)])
    earlier = seq("CN1", "2026-01-01", copy_number=[cn("MYC", call=2)])
    other = seq("CN2", "2026-02-01", copy_number=[cn("CDKN2A", call=-2)])
    f = build(earlier, a, b, other)
    got = genome.cn_results(f)
    assert got["MYC"]["call"] == 2 and got["CDKN2A"]["call"] == -2  # the one test that has each
    tie = got["ERBB2"]
    assert tie["differ"] and tie["call"] is None and tie["changes"] == [-1, 2]
    assert tie["entry_ids"] == ["e0002", "e0003"] and tie["call_text"] == "the tests differ"
    text = ("e0002 amplification (9 copies), e0003 loss (1 copy) on 2026-02-01; the tests "
            "differ and none is picked")
    assert genome.cn_text(tie) == text
    for word in ("amplified", "loss"):  # each call is found, with the tie said
        answer = {r["gene"]: r["text"] for r in genome.search(f, word)["genes"]}
        assert answer["ERBB2"] == text and genome.search(f, word)["note"] is None
    assert genome.search(f, "ERBB2")["genes"][0]["text"] == text
    her2 = next(p for p in genome.pathway_map(f) if p["pathway"] == "HER2 / RTK")
    assert her2["genes"][0]["copy_number"] == text and her2["genes"][0]["statuses"] == []
    assert her2["open"] == ["ERBB2"] and "ERBB2" not in her2["unknown"]
    mutated = build(a, b, seq("T1", "2026-02-01", [var("ERBB2", "p.V777L", 30, 100)]))
    her2 = next(p for p in genome.pathway_map(mutated) if p["pathway"] == "HER2 / RTK")
    assert her2["altered"] == ["ERBB2 (mutated)"] and her2["open"] == ["ERBB2"]  # both shown
    assert her2["genes"][0]["status"].startswith("mutated; e0001 amplification (9 copies), ")


def test_tied_tests_that_agree_give_the_call_with_every_id_and_a_range_of_copies():
    day = "2026-02-01"
    f = build(seq("CN1", day, copy_number=[cn("ERBB2", 8, 2), cn("MYC", call=1)]),
              seq("CN1", day, copy_number=[cn("ERBB2", 9, 2), cn("MYC", call=1)]))
    got = genome.cn_results(f)
    assert got["ERBB2"]["call"] == 2 and not got["ERBB2"]["differ"]
    assert got["ERBB2"]["entry_ids"] == ["e0001", "e0002"] and got["ERBB2"]["copies"] is None
    assert genome.cn_text(got["ERBB2"]) == ("amplification (8 to 9 copies), the same in 2 tests "
                                            "on 2026-02-01 (e0001, e0002)")
    assert genome.cn_text(got["MYC"]) == "gain, the same in 2 tests on 2026-02-01 (e0001, e0002)"
    her2 = next(p for p in genome.pathway_map(f) if p["pathway"] == "HER2 / RTK")
    assert her2["altered"][0].startswith("ERBB2 (amplification (8 to 9 copies), the same in 2")
    assert [r["gene"] for r in genome.search(f, "amplified")["genes"]] == ["ERBB2"]
    two = build(seq("CN1", None, copy_number=[cn("ERBB2", call=2)]),
                seq("CN9", None, copy_number=[cn("ERBB2", call=2)]))  # two samples, undated
    assert genome.cn_text(genome.cn_results(two)["ERBB2"]) == (
        "amplification, the same in 2 undated tests (e0001 of sample CN1, e0002 of sample CN9)")


def test_copy_number_is_read_gene_by_gene_and_an_undated_test_only_fills_gaps():
    deleted = seq("CN1", "2026-01-01", copy_number=[cn("CDKN2A", call=-2)])
    later = seq("CN1", "2026-03-01", copy_number=[cn("ERBB2", call=2)])
    undated = seq("CN1", None, copy_number=[cn("ERBB2", call=-1), cn("MYC", call=2)])
    got = genome.cn_results(build(deleted, later, undated))
    assert got["CDKN2A"]["call"] == -2 and got["ERBB2"]["call"] == 2  # not hidden by later tests
    assert got["MYC"]["undated"] and genome.cn_text(got["MYC"]) == (
        "amplification (as the file calls it) in sample CN1, from an undated test")
    assert not got["ERBB2"]["undated"] and got["ERBB2"]["changes"] == [-1, 2]
    assert genome.cn_text(got["ERBB2"]) == (  # the undated call is not used, and it is named
        "amplification (as the file calls it) in sample CN1 on 2026-03-01; undated, not used: "
        "e0003 loss")


def test_evidence_entries_are_read_by_gene_change_and_cancer():
    f = build(seq("T1", None, [var("PIK3CA", "p.H1047R")]),
              evidence("civic", "EID1", level="A", significance="sensitivity/response",
                       about={"gene": "PIK3CA", "change": "p.H1047R", "cancer": "breast"}),
              evidence("civic", "EID2", level="C", significance="resistance",
                       about={"gene": "PIK3CA", "cancer": "breast"}),
              evidence("civic", "EID3", level="B", about={"gene": "PIK3CA", "change": "p.E545K",
                                                          "cancer": "breast"}),
              evidence("civic", "EID4", level="A", about={"gene": "PIK3CA", "cancer": "lung"}),
              evidence("vep", "PIK3CA:p.His1047Arg", consequence="missense_variant",
                       impact="MODERATE", scores={"AlphaMissense": {"score": 0.5, "call": "x"},
                                                  "odd": "not a dict"}))
    assert [i["ref"] for i in genome.civic_items(f, "PIK3CA", "p.H1047R")] == ["EID1", "EID2"]
    assert [i["ref"] for i in genome.civic_items(f, "PIK3CA")] == ["EID1", "EID3", "EID2"]
    lines = genome.vep_lines(genome.vep_item(f, "PIK3CA", "p.H1047R"))
    assert "missense variant" in lines[0] and "0.500" in lines[1] and len(lines) == 3
    assert genome.vep_item(f, "PIK3CA", "p.K103Nfs*5") is None


def test_search_answers_plain_words_and_says_what_it_cannot_see():
    f = build(seq("T1", None, [var("PIK3CA", "p.H1047R")], assay="exome",
                  counts={"records": 5, "passed": 4, "protein_altering": 1}),
              seq("CN1", None, copy_number=[cn("ERBB2", call=2)]))
    assert [r["gene"] for r in genome.search(f, "amplified")["genes"]] == ["ERBB2"]
    assert genome.search(f, "ERBB2")["pathways"] == ["HER2 / RTK"]
    assert genome.search(f, "PI3K pathway")["pathways"] == ["PI3K / AKT / mTOR"]
    assert genome.search(f, "pik3ca")["variants"][0]["change"] == "p.H1047R"
    assert genome.search(f, "burden")["burden"][0]["passed"] == 4
    assert "not a variant" in genome.search(f, "lymphocytes")["note"]
    assert "cannot answer" in genome.search(build(), "amplified")["note"]
    assert genome.search(f, None)["note"] is None and genome.search(f, "")["genes"] == []


def test_withdrawn_entries_older_versions_and_odd_details():
    f = build(seq("CN1", None, copy_number=[cn("ERBB2", call=2)]))
    gone = add_version(f, withdraw=[f.active[0].id], event="w", now=NOW)
    assert genome.cn_results(gone) == {} and genome.cn_results(gone.at(2))["ERBB2"]["call"] == 2
    odd = Entry(kind="sequencing", name="odd", details={
        "variants": [{"gene": 1}, "x"], "copy_number": [{"gene": "A", "copies": "3"}, 5],
        "segments": [{"chrom": "1", "start": 5, "end": 2}], "counts": [], "purity": "high"})
    f2 = build()
    assert genome.landscape(odd)[0]["call"] is None and genome.segments(odd) == []
    assert genome.allele_fractions(f2, odd) == [] and genome.burden(odd)["measured"] is False
    assert genome.ploidy_check(odd) is None and genome.median_ploidy(odd) is None
    twice = build(seq("CN1", None, copy_number=[cn("ERBB2", call=2), cn("ERBB2", call=0),
                                                cn("MYC", call=1), cn("MYC", call=1)]))
    got = genome.cn_results(twice)  # a gene listed twice in one test: both rows are said
    assert got["ERBB2"]["differ"] and got["ERBB2"]["entry_ids"] == ["e0001"]
    assert "e0001 amplification, e0001 neutral, undated" in genome.cn_text(got["ERBB2"])
    assert genome.cn_text(got["MYC"]).startswith("gain (as the file calls it) in sample CN1")
    assert genome.search(twice, "amplified")["genes"][0]["gene"] == "ERBB2"
    assert genome.pathway_map(twice)[1]["open"] == ["ERBB2"]
