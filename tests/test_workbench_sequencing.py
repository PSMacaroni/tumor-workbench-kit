import dataclasses

from tumorkit.model import HYPOTHESIS, INFERENCE, OBSERVED, Entry, add_version, new_file
from tumorkit.workbench import sequencing

NOW = "2026-01-01T00:00:00+00:00"


def variant(gene, change, vaf):
    return {"gene": gene, "change": change, "consequence": "missense", "vaf": vaf, "alt": None,
            "depth": None}


def sample(name, day, variants, panel=None):
    return Entry(kind="sequencing", name=name, date=day, workbench="sequencing",
                 result=f"{len(variants)} variants",
                 details={"sample": name, "assay": "panel", "panel": panel, "variants": variants,
                          "rejected": 0})


def two_samples(first_panel=None):
    f = new_file("P-0001", "Example", "breast", now=NOW)
    return add_version(f, [
        sample("S2", "2026-06-10", [variant("PIK3CA", "p.H1047R", 0.28),
                                    variant("ESR1", "p.Y537S", 0.05)]),
        sample("S1", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.31)], panel=first_panel),
    ], "two samples", now=NOW)


def test_a_variant_first_seen_later_raises_an_alert():
    f = two_samples()
    alerts = sequencing.WORKBENCH.alerts(f)
    assert len(alerts) == 1
    a = alerts[0]
    assert "ESR1 p.Y537S" in a.what and a.threshold is None and a.consequence == 3
    assert a.rule == "first seen after the first sequenced sample" and a.evidence == OBSERVED
    assert a.opens == ("sequencing", "e0001") and a.date == "2026-06-10"
    assert a.key == "seq:ESR1:p.Y537S:new"


def test_a_second_sample_on_the_first_date_raises_nothing():
    f = add_version(new_file("P-0001", "Example", "breast", now=NOW), [
        sample("tumor", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.31)]),
        sample("plasma", "2026-01-10", [variant("ESR1", "p.Y537S", 0.05)])], "v", now=NOW)
    assert sequencing.WORKBENCH.alerts(f) == []


def test_an_undated_sample_does_not_move_first_or_last_seen():
    f = add_version(two_samples(), [
        sample("S3", None, [variant("PIK3CA", "p.H1047R", 0.2), variant("TP53", "p.R175H", 0.4)])],
        "undated sample", now=NOW)
    by = {v["gene"]: v for v in sequencing.variants(f)}
    assert (by["PIK3CA"]["first_seen"], by["PIK3CA"]["last_seen"]) == ("2026-01-10", "2026-06-10")
    assert (by["TP53"]["first_seen"], by["TP53"]["last_seen"]) == (None, None)
    assert [a.key for a in sequencing.WORKBENCH.alerts(f)] == ["seq:ESR1:p.Y537S:new"]


def test_variants_are_grouped_across_samples_in_date_order():
    by = {(v["gene"], v["change"]): v for v in sequencing.variants(two_samples())}
    pik = by[("PIK3CA", "p.H1047R")]
    assert pik["samples"] == ["S1", "S2"] and pik["vafs"] == [0.31, 0.28]
    assert pik["first_seen"] == "2026-01-10" and pik["last_seen"] == "2026-06-10"
    keys = {x.key for x in sequencing.WORKBENCH.findings(two_samples())}
    assert {k for k in keys if not k.startswith("seq:pathway:")} == {
        "seq:PIK3CA:p.H1047R", "seq:ESR1:p.Y537S"}


def test_a_consequence_is_written_with_spaces_and_stored_as_the_file_spells_it():
    v = {**variant("PIK3CA", "p.H1047R", 0.31), "consequence": "Missense_Mutation"}
    f = add_version(new_file("P-0001", "Example", "breast", now=NOW),
                    [sample("S1", "2026-01-10", [v])], "v", now=NOW)
    texts = [x.text for x in sequencing.WORKBENCH.findings(f) if x.key == "seq:PIK3CA:p.H1047R"]
    texts += sequencing.WORKBENCH.summary(f)["lines"][:1]
    assert all("Missense Mutation" in t and "_" not in t for t in texts)
    assert f.active[0].details["variants"][0]["consequence"] == "Missense_Mutation"


def test_a_gene_the_first_panel_did_not_cover_lowers_the_trust():
    a = sequencing.WORKBENCH.alerts(two_samples(first_panel=["PIK3CA", "TP53"]))[0]
    assert a.trust == "weak" and "did not cover ESR1" in a.why_trust


# ------------------------------------------------------------------ wave 2: sequencing in depth

def typed(name, day, variants, sample_type="", **details):
    e = sample(name, day, variants, panel=details.pop("panel", None))
    extra = {"sample_type": sample_type} if sample_type else {}
    return dataclasses.replace(e, details={**e.details, **extra, **details})


def reads(gene, change, alt, depth):
    return {"gene": gene, "change": change, "consequence": "missense",
            "vaf": round(alt / depth, 4), "alt": alt, "depth": depth}


def evidence(source, ref, **details):
    return Entry(kind="evidence", name=f"{source} {ref}", workbench="evidence",
                 details={"source": source, "ref": ref, "statement": "synthetic item",
                          **details})


def build(*entries, cancer="breast"):
    f = new_file("P-0001", "Example", cancer, now=NOW)
    return add_version(f, list(entries), "v", now=NOW) if entries else f


def test_variants_carry_sample_types_read_counts_and_intervals():
    f = build(typed("T1", "2026-01-10", [reads("PIK3CA", "p.H1047R", 30, 100)], "tissue"),
              typed("P1", "2026-03-10", [variant("PIK3CA", "p.H1047R", 0.02)], "plasma"))
    v = sequencing.variants(f)[0]
    assert v["sample_types"] == ["tissue", "plasma"] and v["alts"] == [30, None]
    assert v["depths"] == [100, None] and v["intervals"][1] is None
    lo, hi = v["intervals"][0]
    assert lo < 0.3 < hi
    found = next(x for x in sequencing.WORKBENCH.findings(f) if x.key == "seq:PIK3CA:p.H1047R")
    assert found.detail["value"] == 0.02 and "uncertainty" not in found.detail


def test_a_variant_first_seen_in_plasma_is_left_to_the_ctdna_workbench():
    f = build(typed("T1", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.3)], "tissue"),
              typed("P1", "2026-06-10", [variant("ESR1", "p.Y537S", 0.01)], "plasma"),
              typed("T2", "2026-07-10", [variant("TP53", "p.R175H", 0.2)]))  # not stated counts
    assert [a.key for a in sequencing.WORKBENCH.alerts(f)] == ["seq:TP53:p.R175H:new"]
    first_plasma = build(typed("P0", "2025-12-01", [variant("ESR1", "p.Y537S", 0.01)], "plasma"),
                         typed("T1", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.3)]))
    assert sequencing.WORKBENCH.alerts(first_plasma) == []  # the first tissue sample is T1


def test_the_ladder_has_five_rungs_from_the_files_evidence_entries():
    f = build(typed("T1", "2026-01-10", [reads("ESR1", "p.Y537S", 18, 160)], "tissue"),
              evidence("civic", "EID1", level="B", significance="resistance",
                       direction="supports", profile="ESR1 Y537S", citation="Synthetic 2020",
                       about={"gene": "ESR1", "change": "p.Y537S", "cancer": "breast",
                              "drug": "Letrozole"}),
              evidence("civic", "EID2", level="A", significance="sensitivity/response",
                       about={"gene": "ESR1", "change": "p.Y537S", "cancer": "breast",
                              "drug": "Fulvestrant"}),
              evidence("vep", "ESR1:p.Tyr537Ser", consequence="missense_variant"))
    rungs = sequencing.ladder(f, "ESR1", "p.Y537S")
    assert [r["rung"] for r in rungs] == [1, 2, 3, 4, 5]
    assert [r["evidence"] for r in rungs] == [OBSERVED, HYPOTHESIS, INFERENCE, HYPOTHESIS,
                                              HYPOTHESIS]
    assert "18 of 160 reads" in rungs[0]["lines"][0] and "2026-01-10" in rungs[0]["lines"][0]
    assert [i["ref"] for i in rungs[1]["items"]] == ["EID2", "EID1"]
    assert rungs[2]["status"] == "present" and "missense variant" in rungs[2]["lines"][0]
    assert [i["ref"] for i in rungs[3]["items"]] == ["EID2"]
    assert [i["ref"] for i in rungs[4]["items"]] == ["EID1"]
    assert rungs[4]["literature"] == []  # no aromatase inhibitor recorded: no trial row
    assert rungs[0]["strengthen"].startswith("the record holds read counts for every sample")
    assert "holds no sample taken after a recorded treatment" in rungs[4]["strengthen"]
    letrozole = Entry(kind="treatment", name="Letrozole", date="2025-12-01",
                      workbench="treatment")
    given = add_version(f, [letrozole], "treatment", now=NOW)
    lines = sequencing.ladder(given, "ESR1", "p.Y537S")[4]["lines"]
    trial = next(x for x in lines if "PADA-1" in x)
    assert "the trial looked at mutations in the ligand-binding domain" in trial
    assert "letrozole (aromatase inhibitor)" in trial and "first-line" in trial
    other = build(typed("T1", None, [variant("ESR1", "p.Y537S", 0.1)]), cancer="colorectal")
    empty = sequencing.ladder(other, "ESR1", "p.Y537S")
    assert all(r["status"] == "not looked up" for r in empty[1:])
    assert empty[4]["literature"] == [] and "not looked up" in empty[1]["lines"][0]
    assert sequencing.ladder(build(), "ESR1", "p.Y537S")[0]["status"] == "none"


def test_the_watchlist_follows_the_recorded_treatments():
    letrozole = Entry(kind="treatment", name="Letrozole", date="2026-01-01",
                      workbench="treatment", details={"drugs": ["letrozole", "palbociclib"]})
    f = build(letrozole, evidence("civic", "EID9", level="C", significance="resistance",
                                  about={"gene": "ESR1", "cancer": "breast", "drug": "Letrozole"},
                                  citation="Synthetic 2021", url="https://civicdb.org/evidence/9"))
    w = sequencing.watchlist(f)
    assert w["evidence"] == HYPOTHESIS and w["note"] is None
    sources = [r["source"] for r in w["rows"]]
    assert any("PADA-1" in s for s in sources) and any("SERENA-6" in s for s in sources)
    assert any(s.startswith("CIViC EID9") for s in sources)
    assert w["rows"][0]["under"] == "letrozole (aromatase inhibitor)"
    assert sequencing.watchlist(build(letrozole, cancer="colorectal"))["rows"] == []
    assert sequencing.watchlist(build())["note"] == "no treatment recorded in this file"


def test_the_longitudinal_grid_says_not_detected_only_where_the_sample_looked():
    f = build(typed("T1", "2026-01-10", [reads("PIK3CA", "p.H1047R", 30, 100)], "tissue",
                    panel=["ESR1", "PIK3CA"]),
              typed("P1", "2026-03-10", [variant("ESR1", "p.Y537S", 0.01)], "plasma",
                    tracked=[{"gene": "ESR1", "change": "p.Y537S"},
                             {"gene": "PIK3CA", "change": "p.H1047R"}]),
              typed("T2", "2026-06-10", [variant("TP53", "p.R175H", 0.2)]))
    lon = sequencing.longitudinal(f)
    assert [s["sample_type"] for s in lon["samples"]] == ["tissue", "plasma", ""]
    cells = {r["gene"]: [c["state"] for c in r["cells"]] for r in lon["rows"]}
    assert cells["PIK3CA"] == ["detected", "not detected", "blank"]   # T2's panel not stated
    assert cells["ESR1"] == ["not detected", "detected", "blank"]
    assert cells["TP53"] == ["blank", "blank", "detected"]
    assert lon["rows"][0]["cells"][0]["lo"] < 0.3 and "never absent" in lon["rule"]
    assert any("not directly comparable" in n for n in lon["notes"])
    assert sequencing.longitudinal(build())["rows"] == []


def copy_number(name="CN1", day="2026-02-01", ploidy=4.0):
    """A gene-level test large enough for the median rule (500 genes at 1 copy on 10
    chromosomes: median 1), with a stated ploidy of 4 beside it."""
    rows = [{"gene": f"G{i}", "copies": 1, "chrom": str(i % 10 + 1)} for i in range(500)]
    rows += [{"gene": "ERBB2", "copies": 8}, {"gene": "CDKN2A", "call": -2},
             {"gene": "GENE_Z", "copies": 20}, {"gene": "PTEN", "copies": 1},
             {"gene": "AKT1", "copies": 1}]
    return Entry(kind="sequencing", name=name, date=day, workbench="sequencing",
                 details={"sample": name, "assay": "gene level", "variants": [],
                          "ploidy": ploidy, "copy_number": rows})


def test_copy_number_burden_and_pathways_become_findings_and_alerts():
    t = typed("T1", "2026-01-10", [reads("PIK3CA", "p.H1047R", 30, 100)], "tissue",
              assay="whole exome", counts={"records": 90, "passed": 76, "protein_altering": 1})
    f = build(t, copy_number())
    found = {x.key: x for x in sequencing.WORKBENCH.findings(f)}
    assert {"seq:cn:ERBB2", "seq:cn:CDKN2A", "seq:cn:PTEN", "seq:burden:e0001",
            "seq:pathway:PI3K / AKT / mTOR", "seq:cn:others:e0002"} <= set(found)
    assert "seq:cn:GENE_Z" not in found  # not a gene of interest: in the test's count
    others = found["seq:cn:others:e0002"]
    assert others.text.startswith("Sample CN1 (e0002), genes outside the genes of interest: 1 "
                                  "amplified or deeply deleted (GENE_Z: amplification); ")
    assert "500 gained or lost (G0: loss; " in others.text and "and 495 more" in others.text
    assert others.evidence == INFERENCE and "the rule" in others.text
    assert others.detail == {"value": 1} and others.entry_ids == ("e0002",)
    assert found["seq:cn:PTEN"].text == (
        "PTEN: loss (1 copy, by the rule against ploidy 4 (stated), placeholder cutoffs) in "
        "sample CN1.")
    assert found["seq:cn:ERBB2"].evidence == INFERENCE  # copies against an estimated ploidy
    assert found["seq:cn:CDKN2A"].evidence == OBSERVED  # the file's own call
    alerts = {a.key: a for a in sequencing.WORKBENCH.alerts(f)}
    assert set(alerts) == {"seq:cn:ERBB2:2", "seq:cn:CDKN2A:-2", "seq:ploidy:e0002"}
    assert alerts["seq:cn:ERBB2:2"].threshold.kind == "placeholder"
    assert "placeholder cutoffs" in alerts["seq:cn:ERBB2:2"].what
    assert alerts["seq:cn:ERBB2:2"].evidence == INFERENCE
    assert alerts["seq:cn:CDKN2A:-2"].threshold is None  # the file's own call
    assert alerts["seq:cn:ERBB2:2"].trust == "weak"  # median rule 1 against a stated 4
    assert alerts["seq:ploidy:e0002"].evidence == INFERENCE
    burden = found["seq:burden:e0001"]
    assert burden.evidence == INFERENCE and abs(burden.detail["value"] - 1 / 38) < 1e-9
    assert burden.detail["uncertainty"]["low"] < 1 / 38 < burden.detail["uncertainty"]["high"]
    assert sequencing.WORKBENCH.summary(f)["headline"].startswith("1 variant in 1 sample")
    assert sequencing.WORKBENCH.summary(build(copy_number()))["headline"] == \
        "Copy number in 1 sample"
    crc = build(copy_number(), cancer="colorectal")  # genes of interest only from variants
    assert [a.key for a in sequencing.WORKBENCH.alerts(crc)] == ["seq:ploidy:e0001"]
    crc_found = {x.key for x in sequencing.WORKBENCH.findings(crc)}
    assert "seq:cn:others:e0001" in crc_found  # ERBB2, CDKN2A, GENE_Z: never silent
    assert not any(k.startswith("seq:pathway") for k in crc_found)


def test_a_seg_only_file_is_summarised_as_copy_number():
    seg = Entry(kind="sequencing", name="S1", date="2026-02-01", workbench="sequencing",
                details={"sample": "S1", "assay": "segments (log2 ratio)", "variants": [],
                         "segments": [{"chrom": "1", "start": 1, "end": 9, "log2": 0.3}]})
    assert sequencing.WORKBENCH.summary(build(seg))["headline"] == "Copy number in 1 sample"


def test_two_samples_sharing_a_name_keep_their_own_keys():
    counts = {"records": 9, "passed": 8, "protein_altering": 3}
    f = build(typed("TUMOR", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.3)], counts=counts),
              typed("TUMOR", "2026-06-10", [variant("PIK3CA", "p.H1047R", 0.2)], counts=counts))
    keys = [x.key for x in sequencing.WORKBENCH.findings(f) if x.key.startswith("seq:burden")]
    assert keys == ["seq:burden:e0001", "seq:burden:e0002"]


def cn_test(day="2026-02-01", name="CN1", **genes):
    """A copy-number test: each gene as a call, or as (copies, call), or as {"copies": n}."""
    rows = [{"gene": g, **(x if isinstance(x, dict) else {"copies": x[0], "call": x[1]}
                            if isinstance(x, tuple) else {"call": x})} for g, x in genes.items()]
    return Entry(kind="sequencing", name=name, date=day, workbench="sequencing",
                 details={"sample": name, "variants": [], "copy_number": rows})


def cn_said(file) -> tuple[dict, dict]:
    found = {x.key: x for x in sequencing.WORKBENCH.findings(file) if x.key.startswith("seq:cn")}
    alerts = {a.key: a for a in sequencing.WORKBENCH.alerts(file) if a.key.startswith("seq:cn")}
    return found, alerts


def test_tied_tests_that_agree_raise_the_finding_and_the_alert():
    found, alerts = cn_said(build(cn_test(ERBB2=(8, 2)), cn_test(ERBB2=(9, 2))))
    assert found["seq:cn:ERBB2"].text == ("ERBB2: amplification (8 to 9 copies), the same in 2 "
                                          "tests on 2026-02-01 (e0001, e0002).")
    assert found["seq:cn:ERBB2"].entry_ids == ("e0001", "e0002")
    assert found["seq:cn:ERBB2"].detail == {"value": None, "call": 2}
    a = alerts["seq:cn:ERBB2:2"]
    assert a.trust == "moderate" and a.evidence == OBSERVED and a.date == "2026-02-01"
    assert a.what == found["seq:cn:ERBB2"].text[:-1] and a.opens == ("sequencing", "e0001")


def test_tied_tests_that_differ_say_each_call_and_still_raise_the_alert_as_a_tie():
    found, alerts = cn_said(build(cn_test(ERBB2=(1, -1)), cn_test(ERBB2=(9, 2))))
    text = ("e0001 loss (1 copy), e0002 amplification (9 copies) on 2026-02-01; the tests differ "
            "and none is picked")
    assert found["seq:cn:ERBB2"].text == f"ERBB2: {text}." and set(found) == {"seq:cn:ERBB2"}
    a = alerts["seq:cn:ERBB2:2"]  # the amplification one test calls is never silent
    assert a.what == f"ERBB2 amplification in a tie: {text}" and a.trust == "weak"
    assert a.opens == ("sequencing", "e0002") and "none is picked" in a.why_trust
    assert set(alerts) == {"seq:cn:ERBB2:2"}
    _, both = cn_said(build(cn_test(ERBB2=2), cn_test(ERBB2=-2)))
    assert set(both) == {"seq:cn:ERBB2:2", "seq:cn:ERBB2:-2"}  # one alert a call, keys apart
    assert all(a.trust == "weak" and "in a tie" in a.what for a in both.values())
    assert both["seq:cn:ERBB2:-2"].opens == ("sequencing", "e0002")
    _, quiet = cn_said(build(cn_test(ERBB2=1), cn_test(ERBB2=-1)))
    assert quiet == {}  # a gain against a loss: said in the finding, no alert


def test_a_called_result_stays_beside_a_later_test_with_no_call_or_without_the_gene():
    f = build(cn_test("2026-01-01", ERBB2=(8, 2)), cn_test("2026-03-01", ERBB2={"copies": 9}))
    found, alerts = cn_said(f)
    assert found["seq:cn:ERBB2"].text == (
        "ERBB2: amplification (8 copies, as the file calls it) in sample CN1 on 2026-01-01; "
        "measured, not called: e0002 (9 copies) on 2026-03-01.")
    assert alerts["seq:cn:ERBB2:2"].date == "2026-01-01"
    assert alerts["seq:cn:ERBB2:2"].opens == ("sequencing", "e0001")
    g = build(cn_test("2026-01-01", CDKN2A=-2), cn_test(ERBB2=2))  # a later test without CDKN2A
    found, alerts = cn_said(g)
    assert "seq:cn:CDKN2A" in found and "seq:cn:CDKN2A:-2" in alerts
    h = build(cn_test("2026-01-01", ERBB2=2), cn_test("2026-03-01", ERBB2=0))  # replaced
    found, alerts = cn_said(h)
    assert alerts == {} and found["seq:cn:ERBB2"].text.endswith(
        "on 2026-03-01; earlier: e0001 amplification on 2026-01-01.")
    assert found["seq:cn:ERBB2"].detail["call"] == 0


def test_other_genes_are_counted_once_by_their_result_in_one_finding_a_group_of_tests():
    many = {f"Z{i}": 2 for i in range(7)}
    f = build(cn_test(**many), cn_test(**dict.fromkeys(many, 0)))
    found, _ = cn_said(f)
    ties = found["seq:cn:others:2026-02-01:e0001+e0002"]  # the date and every id in the key
    assert ties.text.startswith("2 copy-number tests on 2026-02-01 (e0001, e0002), genes outside "
                                "the genes of interest: 7 where the tests differ and none is "
                                "picked (Z0: e0001 amplification, e0002 neutral; ")
    assert "and 2 more" in ties.text and ties.detail == {"value": 0} and len(found) == 1
    # three tests of one date with different gene sets: two groups, two keys
    g = build(cn_test(X1=2, X2=2), cn_test(X1=0, X2=0), cn_test(X1=2))
    keys = [x.key for x in sequencing.WORKBENCH.findings(g)]
    assert keys == ["seq:cn:others:2026-02-01:e0001+e0002+e0003",
                    "seq:cn:others:2026-02-01:e0001+e0002"]
    # a result a later called test replaced is not counted, and it is still said
    h = build(cn_test("2026-01-01", X1=2, X2=-1, X3=1), cn_test("2026-03-01", X1=0, X2=-2))
    found, _ = cn_said(h)
    assert found["seq:cn:others:e0002"].text == (
        "Sample CN1 (e0002), genes outside the genes of interest: 1 amplified or deeply deleted "
        "(X2: deep deletion; earlier: e0001 loss on 2026-01-01); 1 neutral here and changed in "
        "another test (X1: neutral; earlier: e0001 amplification on 2026-01-01); by the file's "
        "calls.")
    assert found["seq:cn:others:e0002"].detail == {"value": 1}
    assert found["seq:cn:others:e0001"].text == (
        "Sample CN1 (e0001), genes outside the genes of interest: 1 gained or lost (X3: gain); "
        "by the file's calls.")


def test_the_variants_first_seen_in_a_later_sample_are_one_public_list():
    f = two_samples(first_panel=["PIK3CA", "TP53"])
    assert sequencing.first_seen_later(f) == [
        {"gene": "ESR1", "change": "p.Y537S", "entry_id": "e0001", "sample": "S2",
         "date": "2026-06-10", "first_entry_id": "e0002", "covered": False}]
    assert sequencing.first_seen_later(two_samples())[0]["covered"] is True
    alert = sequencing.WORKBENCH.alerts(f)[0]  # the alert is raised from the same list
    assert alert.opens == ("sequencing", "e0001") and alert.date == "2026-06-10"
    undated = build(sample("S1", None, [variant("PIK3CA", "p.H1047R", 0.3)]),
                    sample("S2", "2026-06-10", [variant("ESR1", "p.Y537S", 0.05)]))
    assert sequencing.first_seen_later(undated) == []  # S2 is the first dated sample
    plasma = build(typed("T1", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.3)], "tissue"),
                   typed("P1", "2026-06-10", [variant("ESR1", "p.Y537S", 0.01)], "plasma"))
    assert sequencing.first_seen_later(plasma) == [] and sequencing.first_seen_later(build()) == []


def test_a_maf_without_a_filter_column_says_so_in_the_burden():
    counts = {"records": 9, "passed": 9, "protein_altering": 3, "filtered": False}
    f = build(typed("T1", "2026-01-10", [variant("PIK3CA", "p.H1047R", 0.3)], counts=counts,
                    territory_mb=1.5))
    burden = next(x for x in sequencing.WORKBENCH.findings(f) if x.key == "seq:burden:e0001")
    assert "every record in the file (it has no filter column" in burden.text
    assert "passed the file's filter" not in burden.text


def test_withdrawn_entries_older_versions_and_hand_edited_details():
    f = two_samples()
    gone = add_version(f, withdraw=["e0001"], event="withdrawn", now=NOW)
    assert sequencing.WORKBENCH.alerts(gone) == []
    assert [a.key for a in sequencing.WORKBENCH.alerts(gone.at(2))] == ["seq:ESR1:p.Y537S:new"]
    odd = Entry(kind="sequencing", name="odd", date="2026-08-01", id="e9999", details={
        "variants": [{"gene": "X", "change": "p.A1B", "vaf": "high", "alt": "3", "depth": -1},
                     {"gene": 5}, "text"], "panel": "PIK3CA", "tracked": "x",
        "copy_number": "none", "sample_type": 7, "counts": {"records": 1}})
    last = f.versions[-1]  # a hand-edited entry the model would refuse: the functions answer
    f2 = dataclasses.replace(f, entries=f.entries + (odd,), versions=f.versions[:-1] + (
        dataclasses.replace(last, entry_ids=last.entry_ids + ("e9999",)),))
    for fn in (sequencing.variants, sequencing.longitudinal, sequencing.watchlist,
               sequencing.WORKBENCH.findings, sequencing.WORKBENCH.alerts,
               sequencing.WORKBENCH.summary):
        fn(f2)
    assert sequencing.ladder(f2, "X", "p.A1B")[0]["status"] == "observed"
    assert all(isinstance(m["rule"], str) for m in sequencing.methods())
