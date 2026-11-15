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


def test_variants_are_grouped_across_samples_in_date_order():
    by = {(v["gene"], v["change"]): v for v in sequencing.variants(two_samples())}
    pik = by[("PIK3CA", "p.H1047R")]
    assert pik["samples"] == ["S1", "S2"] and pik["vafs"] == [0.31, 0.28]
    assert pik["first_seen"] == "2026-01-10" and pik["last_seen"] == "2026-06-10"
    keys = {x.key for x in sequencing.WORKBENCH.findings(two_samples())}
    assert keys == {"seq:PIK3CA:p.H1047R", "seq:ESR1:p.Y537S"}


def test_a_gene_the_first_panel_did_not_cover_lowers_the_trust():
    a = sequencing.WORKBENCH.alerts(two_samples(first_panel=["PIK3CA", "TP53"]))[0]
    assert a.trust == "weak" and "did not cover ESR1" in a.why_trust
