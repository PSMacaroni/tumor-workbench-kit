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


def test_copy_number_calls_at_their_cutoffs():  # MuFFLe++'s own cases
    assert [genome.cn_call(c, 2) for c in (0, 1, 2, 3, 4, 5)] == [-2, -1, 0, 1, 2, 2]
    assert [genome.cn_call(c, 3) for c in (2, 3, 5, 6)] == [-1, 0, 1, 2]
    assert genome.cn_call(None, 2) is None and genome.cn_call(float("nan"), 2) is None
    assert genome.cn_call(2, None) is None and genome.cn_call(-1, 2) is None
    assert genome.cn_call(True, 2) is None and genome.cn_call(2.4, 2.3) == 0  # both rounded
    assert genome.AMPLIFICATION.kind == genome.LOSS_GAIN.kind == PLACEHOLDER


def test_landscape_in_genome_order_the_files_call_wins_and_the_median_rule():
    e = seq("CN1", "2026-02-01", copy_number=[
        cn("ERBB2", 8, chrom="17", start=39_687_914), cn("MYC", 3, chrom="8", start=127_735_434),
        cn("CDKN2A", 0, chrom="9", start=21_967_752), cn("TP53", 2, -1, chrom="17", start=7_661),
        cn("GENE_X", 2), cn("PTEN", 2, chrom="10", start=87_863_113)])
    f = build(e)
    rows = genome.landscape(f.active[0])
    assert [r["gene"] for r in rows] == ["MYC", "CDKN2A", "PTEN", "TP53", "ERBB2", "GENE_X"]
    by = {r["gene"]: r for r in rows}
    assert by["ERBB2"]["ploidy"] == 2 and by["ERBB2"]["ploidy_from"] == "median rule"
    assert by["ERBB2"]["call_text"] == "amplification" and by["ERBB2"]["call_from"] == "rule"
    assert by["TP53"]["call"] == -1 and by["TP53"]["call_from"] == "file"  # observed: it wins
    assert by["TP53"]["rule_call"] == 0 and genome.threshold(by["TP53"]) is None
    assert by["CDKN2A"]["call"] == -2 and genome.threshold(by["CDKN2A"]) is genome.DEEP_DELETION
    assert genome.threshold(by["ERBB2"]) is genome.AMPLIFICATION
    stated = genome.landscape(seq("CN2", None, copy_number=[cn("ERBB2", 8)], ploidy=4.0))
    assert stated[0]["call_text"] == "amplification" and stated[0]["ploidy_from"] == "stated"


def test_two_ploidy_estimates_that_disagree_are_flagged():
    same = seq("S", None, copy_number=[cn("A", 2), cn("B", 2)], ploidy=2.3)
    assert genome.ploidy_check(same)["disagree"] is False
    off = genome.ploidy_check(seq("S", None, copy_number=[cn("A", 1), cn("B", 1)], ploidy=2.1))
    assert off["disagree"] and "in doubt" in off["text"] and off["evidence"] == INFERENCE
    assert genome.ploidy_check(seq("S", None, copy_number=[cn("A", 2)])) is None
    assert genome.ploidy_check(seq("S", None, ploidy=2.0)) is None


def test_burden_counts_and_the_rate_only_with_a_territory():
    counts = {"records": 120, "passed": 76, "protein_altering": 30}
    exome = genome.burden(seq("T", None, assay="whole exome", counts=counts))
    assert exome["measured"] and exome["territory_mb"] == genome.EXOME_MB == 38.0
    assert abs(exome["rate"] - 76 / 38) < 1e-9 and exome["territory_source"] is genome.EXOME_SOURCE
    assert exome["evidence"] == {"count": OBSERVED, "rate": INFERENCE}
    assert exome["reference"]["rate"] == 10.0 and "never applied" in exome["reference"][
        "source"].cite
    panel = genome.burden(seq("T", None, counts=counts, territory_mb=1.5))
    assert panel["territory_mb"] == 1.5 and panel["territory_source"] is None
    none = genome.burden(seq("T", None, counts=counts))
    assert none["rate"] is None and "not stated" in none["text"]
    assert genome.burden(seq("T", None))["measured"] is False
    assert genome.burden(seq("T", None, counts={"records": "x"}))["measured"] is False


def test_allele_fractions_with_their_interval_and_the_clonal_range():  # MuFFLe++'s cases
    e = seq("T1", "2026-01-01", [var("A", "p.X1Y", 40, 100), var("B", "p.X2Y", 5, 200),
                                 var("C", "p.X3Y")],
            purity=0.5, copy_number=[cn("A", 2), cn("B", 2), cn("C", 2)])
    f = build(e)
    a, b, c = genome.allele_fractions(f, f.active[0])
    assert a["vaf"] == 0.4 and a["lo"] < 0.4 < a["hi"] and a["fit"] == "within the clonal range"
    assert a["clonal_range"] == (0.25, 0.5) and abs(a["ccf"] - 1.6) < 1e-9  # 2 x vaf / purity
    assert b["fit"].startswith("below the clonal range")
    assert c["vaf"] is None and c["fit"].startswith("not assessed")
    assert a["evidence"]["reads"] == OBSERVED and a["evidence"]["fit"] == INFERENCE
    # copies from a copy-number entry of the same sample; plasma is never fitted
    split = build(seq("T1", "2026-01-01", [var("A", "p.X1Y", 40, 100)], purity=0.5),
                  seq("T1", "2026-01-02", copy_number=[cn("A", 2)]))
    assert genome.allele_fractions(split, split.active[0])[0]["copies"] == 2
    plasma = seq("P1", None, [var("A", "p.X1Y", 4, 100)], sample_type="plasma")
    got = genome.allele_fractions(build(plasma), plasma)[0]
    assert "plasma" in got["fit"] and got["ccf"] is None and got["clonal_range"] is None


def test_pathway_map_marks_mutated_amplified_unknown_and_not_altered():
    f = build(seq("T1", "2026-01-01", [var("PIK3CA", "p.H1047R", 30, 100)],
                  panel=["PIK3CA", "AKT1"]),
              seq("CN1", "2026-01-02", copy_number=[cn("ERBB2", call=2), cn("PTEN", call=-1)]))
    paths = {p["pathway"]: p for p in genome.pathway_map(f)}
    pi3k = {n["gene"]: n for n in paths["PI3K / AKT / mTOR"]["genes"]}
    assert pi3k["PIK3CA"]["status"] == "mutated" and pi3k["PTEN"]["status"] == "loss"
    assert pi3k["AKT1"]["status"] == "not altered"   # on the panel, not found
    assert pi3k["PIK3R1"]["status"] == "not measured"  # unknown, never normal
    assert paths["PI3K / AKT / mTOR"]["altered"] == ["PIK3CA (mutated)", "PTEN (loss)"]
    assert paths["HER2 / RTK"]["genes"][0]["status"] == "amplification"
    assert all(p["evidence"] == HYPOTHESIS for p in paths.values())
    assert all(s["pmid"] and s["says"] for p in paths.values() for s in p["sources"])
    assert genome.pathway_map(build(seq("T1", None, [var("PIK3CA", "p.H1047R")]),
                                    cancer="colorectal")) == []  # no row: silent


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
    assert genome.latest_cn(gone) == {} and genome.latest_cn(gone.at(2))["ERBB2"]["call"] == 2
    odd = Entry(kind="sequencing", name="odd", details={
        "variants": [{"gene": 1}, "x"], "copy_number": [{"gene": "A", "copies": "3"}, 5],
        "segments": [{"chrom": "1", "start": 5, "end": 2}], "counts": [], "purity": "high"})
    f2 = build()
    assert genome.landscape(odd)[0]["call"] is None and genome.segments(odd) == []
    assert genome.allele_fractions(f2, odd) == [] and genome.burden(odd)["measured"] is False
    assert genome.ploidy_check(odd) is None and genome.median_ploidy(odd) is None
