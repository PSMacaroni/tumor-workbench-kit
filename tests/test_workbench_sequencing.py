from tumorkit.model import OBSERVED, Entry, add_version, new_file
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
    assert keys == {"seq:PIK3CA:p.H1047R", "seq:ESR1:p.Y537S"}


def test_a_consequence_is_written_with_spaces_and_stored_as_the_file_spells_it():
    v = {**variant("PIK3CA", "p.H1047R", 0.31), "consequence": "Missense_Mutation"}
    f = add_version(new_file("P-0001", "Example", "breast", now=NOW),
                    [sample("S1", "2026-01-10", [v])], "v", now=NOW)
    texts = [x.text for x in sequencing.WORKBENCH.findings(f)]
    texts += sequencing.WORKBENCH.summary(f)["lines"]
    assert all("Missense Mutation" in t and "_" not in t for t in texts)
    assert f.active[0].details["variants"][0]["consequence"] == "Missense_Mutation"


def test_a_gene_the_first_panel_did_not_cover_lowers_the_trust():
    a = sequencing.WORKBENCH.alerts(two_samples(first_panel=["PIK3CA", "TP53"]))[0]
    assert a.trust == "weak" and "did not cover ESR1" in a.why_trust
