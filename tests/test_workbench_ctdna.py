"""ctDNA: calls against the detection limit, molecular response, origin, trial triggers, low
shedding and lead-lag, on hand-written synthetic files."""

from dataclasses import replace

import pytest

from tumorkit import workbench
from tumorkit.intake import ctdna_csv, ingest
from tumorkit.model import (
    HYPOTHESIS,
    LITERATURE,
    OBSERVED,
    PLACEHOLDER,
    Entry,
    add_version,
    new_file,
)
from tumorkit.workbench import ctdna

PIK, ESR, CH = ("PIK3CA", "p.H1047R"), ("ESR1", "p.Y537S"), ("DNMT3A", "p.R882H")
NOW = "2026-01-01T00:00:00+00:00"


@pytest.fixture(autouse=True)
def registered():
    workbench.register(ctdna.WORKBENCH)  # until the lead adds "ctdna" to WORKBENCHES


def plasma(date, found=None, tracked=None, limit=0.001, tf=None, **extra):
    """A plasma draw: ``found`` maps (gene, change) to its allele fraction; ``tracked`` lists
    what was looked for (by default the found ones)."""
    found = found or {}
    tracked = list(found) if tracked is None else tracked
    details = {"sample": f"P {date}", "assay": "synthetic", "panel": None, "rejected": 0,
               "sample_type": "plasma", "detection_limit": limit, "tumor_fraction": tf,
               "tracked": [{"gene": g, "change": c} for g, c in tracked],
               "variants": [{"gene": g, "change": c, "consequence": "", "vaf": v, "alt": None,
                             "depth": None} for (g, c), v in found.items()]}
    details.update(extra)
    return Entry(kind="sequencing", name="Plasma ctDNA", date=date, workbench="ctdna",
                 details=details)


def tissue(date, *pairs, panel=None, sample_type="tissue"):
    d = {"sample": "T1", "assay": "", "panel": panel, "rejected": 0,
         "variants": [{"gene": g, "change": c, "vaf": 0.3} for g, c in pairs]}
    if sample_type:
        d["sample_type"] = sample_type
    return Entry(kind="sequencing", name="Tumor", date=date, details=d)


def tx(name, start, end=None, **details):
    return Entry(kind="treatment", name=name, date=start, end_date=end, details=details)


def make(*entries, cancer="breast"):
    return add_version(new_file("P-1", "Synthetic", cancer, kind="synthetic", now=NOW),
                       entries, "x", now=NOW)


def calls(file, pair):
    return [r["call"] for r in ctdna.series(file) if (r["gene"], r["change"]) == pair]


def every_word(file) -> str:
    parts = [f.text for f in ctdna.findings(file)] + [a.what + a.rule for a in ctdna.alerts(file)]
    parts += [str(t) for t in ctdna.triggers(file)] + [str(m) for m in ctdna.methods()]
    return " ".join(parts).lower()


def test_the_example_route_through_the_workbench():
    f = make(tx("Letrozole", "2024-07-01", "2026-03-09", intent="adjuvant"),
             tx("Fulvestrant with palbociclib", "2026-03-17"), tissue("2024-03-20", PIK))
    f, _ = ingest(f, ctdna_csv.read(ctdna_csv.EXAMPLE), "ctDNA", now=NOW)
    assert calls(f, PIK) == ["detected", "rising", "rising", "falling"]
    assert calls(f, ESR) == ["not detected", "not detected", "new", "falling"]
    rows = ctdna.series(f)
    assert [r["pointer"] for r in rows if r["pointer"]] == ["C1", "C2", "C3", "C4", "C5", "C6",
                                                           "C7", "C8"]
    first = rows[0]
    assert first["therapy"] == ["Letrozole"] and first["limit_source"] == "assay"
    keys = {x.key for x in ctdna.findings(f)}
    assert {"ctdna:PIK3CA:p.H1047R", "ctdna:ch:DNMT3A:p.R882H",
            "ctdna:trigger:ESR1:p.Y537S:2025-12-09",
            "ctdna:mr:maximum-allele-fraction:2026-04-21"} <= keys
    assert ctdna.summary(f)["count"] == 4
    words = every_word(f)
    for bad in ("switch", "recommend", "should"):
        assert bad not in words, bad
    assert "no consensus" in words and "molecular response" in words


def test_no_plasma_sample():
    f = make(tissue("2024-03-20", PIK), tissue("2024-05-01", PIK, sample_type=""))
    assert ctdna.series(f) == [] and ctdna.findings(f) == [] and ctdna.alerts(f) == []
    assert ctdna.response(f) == [] and ctdna.triggers(f) == [] and ctdna.lead_lag(f) == []
    assert ctdna.summary(f) == {"headline": "No plasma (ctDNA) sample", "lines": [], "count": 0}


def test_one_draw_and_an_undated_one():
    f = make(plasma("2026-01-05", {PIK: 0.01}), replace(plasma(None, {ESR: 0.02})))
    assert calls(f, PIK) == ["detected"] and calls(f, ESR) == []
    assert ctdna.response(f) == [] and ctdna.summary(f)["count"] == 1


def test_detection_at_the_limit_and_below_it():
    f = make(plasma("2026-01-05", {PIK: 0.001}), plasma("2026-02-05", {PIK: 0.0009}))
    rows = ctdna.series(f)
    assert [r["detected"] for r in rows] == [True, False]
    assert rows[1]["call"] == "not detected" and "below the detection limit" in rows[1]["rule"]
    assert "reported at 0.09%" in rows[1]["rule"]


def test_the_placeholder_limit_when_the_sample_states_none():
    f = make(plasma("2026-01-05", {PIK: 0.0005}, limit=None), plasma("2026-02-05", {PIK: 0.002},
                                                                     limit=None))
    rows = ctdna.series(f)
    assert [r["limit_source"] for r in rows] == ["placeholder", "placeholder"]
    assert [r["call"] for r in rows] == ["not detected", "new"]
    [alert] = ctdna.alerts(f)
    assert alert.threshold.kind == PLACEHOLDER and alert.key == "ctdna:PIK3CA:p.H1047R:new"
    assert alert.evidence == OBSERVED and alert.trust == "weak"


def test_not_on_the_assay_and_coverage_not_stated_are_never_not_detected():
    on_panel = plasma("2026-02-05", {}, tracked=[ESR])
    untold = plasma("2026-03-05", {}, tracked=[])
    by_panel = plasma("2026-04-05", {}, tracked=[], panel=["PIK3CA"])
    f = make(plasma("2026-01-05", {PIK: 0.01}), on_panel, untold, by_panel)
    assert calls(f, PIK) == ["detected", "not on the assay", "coverage not stated",
                             "not detected"]
    finding = next(x for x in ctdna.findings(f) if x.key == "ctdna:PIK3CA:p.H1047R")
    assert "detected in 1 of 2 covered draws" in finding.text


def test_a_first_appearance_raises_a_new_call_and_clearance_needs_two_draws():
    f = make(plasma("2026-01-05", {}, tracked=[PIK]), plasma("2026-02-05", {PIK: 0.01}))
    assert calls(f, PIK) == ["not detected", "new"]
    assert [a.key for a in ctdna.alerts(f)] == ["ctdna:PIK3CA:p.H1047R:new"]
    g = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {}, tracked=[PIK]),
             plasma("2026-03-05", {}, tracked=[PIK]), plasma("2026-04-05", {PIK: 0.004}))
    assert calls(g, PIK) == ["detected", "not detected", "cleared", "new"]


def test_rising_falling_and_stable_at_the_placeholder_ratios():
    f = make(*(plasma(f"2026-0{m}-05", {PIK: v}) for m, v in
               enumerate((0.01, 0.02, 0.01, 0.012, 0.006), start=1)))
    assert calls(f, PIK) == ["detected", "rising", "falling", "stable", "falling"]
    rising = next(r for r in ctdna.series(f) if r["call"] == "rising")
    assert rising["ratio"] == 2.0


def band(file, metric="maximum allele fraction"):
    return [m for m in ctdna.response(file) if m["metric"] == metric]


@pytest.mark.parametrize("after,mr50,mr90,mr100", [
    (0.0051, False, False, False), (0.005, True, False, False), (0.001, True, True, False),
    (None, True, True, True)])
def test_molecular_response_bands_at_50_and_90_percent_and_clearance(after, mr50, mr90, mr100):
    later = plasma("2026-03-01", {PIK: after}) if after else plasma("2026-03-01", {},
                                                                    tracked=[PIK])
    f = make(tx("Drug A", "2026-02-01"), plasma("2026-01-05", {PIK: 0.01}), later)
    [m] = band(f)
    assert m["met"] == {"MR50": mr50, "MR90": mr90, "MR100": mr100}
    assert m["source"].kind == LITERATURE and "no consensus" in m["band"]
    assert m["basis"].startswith("the last draw on or before the start of Drug A")


def test_molecular_response_by_tumor_fraction_and_what_cannot_be_computed():
    f = make(plasma("2026-01-05", {PIK: 0.01}, tf=0.04), plasma("2026-02-05", {PIK: 0.02}, tf=0.0))
    [m] = band(f, "tumor fraction")
    assert m["change_pct"] == -100.0 and m["met"]["MR100"] is None  # 0 is "none estimated"
    g = make(plasma("2026-01-05", {}, tracked=[PIK], tf=0.0), plasma("2026-02-05", {PIK: 0.02},
                                                                     tf=0.01))
    assert band(g)[0]["band"].startswith("not computable: nothing detected at the baseline")
    assert band(g, "tumor fraction")[0]["band"].startswith("not computable")
    h = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {ESR: 0.02}))
    assert band(h)[0]["band"].startswith("not computable: no tumor-picture variant")
    k = make(tx("Drug A", "2025-01-01"), plasma("2026-01-05", {PIK: 0.01}),
             plasma("2026-02-05", {PIK: 0.02}))
    assert ctdna.response(k) == []  # no draw before the treatment began


def test_origin_tumor_matched_possible_ch_and_unconfirmed():
    f = make(tissue("2024-03-20", PIK, panel=["DNMT3A", "PIK3CA"]),
             plasma("2026-01-05", {PIK: 0.01, CH: 0.01, ESR: 0.01}))
    by = {o["gene"]: o for o in ctdna.origins(f)}
    assert by["PIK3CA"]["origin"] == "tumor-matched" and by["PIK3CA"]["in_picture"]
    assert by["DNMT3A"]["origin"] == "possible clonal hematopoiesis"
    assert not by["DNMT3A"]["in_picture"] and "was on the tumor's panel" in by["DNMT3A"]["why"]
    assert by["ESR1"]["origin"] == "not in the tumor sequencing" and by["ESR1"]["in_picture"]
    assert "was not on the tumor's panel" in by["ESR1"]["why"]
    ch = next(x for x in ctdna.findings(f) if x.key == "ctdna:ch:DNMT3A:p.R882H")
    assert ch.evidence == HYPOTHESIS
    alone = make(plasma("2026-01-05", {CH: 0.01}))
    assert "no tumor sequencing" in ctdna.origins(alone)[0]["why"]


def test_an_esr1_rise_under_an_aromatase_inhibitor_is_a_hypothesis_never_a_switch():
    f = make(tx("Letrozole", "2025-01-01", intent="palliative"),
             plasma("2026-01-05", {}, tracked=[ESR]), plasma("2026-02-05", {ESR: 0.01}))
    [t] = ctdna.triggers(f)
    assert t["applies"] and t["evidence"] == HYPOTHESIS and t["on"] == ["Letrozole"]
    assert dict((a, r) for a, _, r in t["compare"])["Setting"] == "palliative"
    alert = next(a for a in ctdna.alerts(f) if a.key == "ctdna:trigger:ESR1")
    assert alert.evidence == HYPOTHESIS and alert.threshold.kind == LITERATURE
    assert "switch" not in every_word(f)
    other = make(tx("Tamoxifen", "2025-01-01"), plasma("2026-01-05", {}, tracked=[ESR]),
                 plasma("2026-02-05", {ESR: 0.01}))
    [t] = ctdna.triggers(other)
    assert not t["applies"] and "does not apply" in t["what"]
    assert not any(a.key == "ctdna:trigger:ESR1" for a in ctdna.alerts(other))


def test_another_cancer_has_no_triggers_and_no_marker():
    f = make(tx("Letrozole", "2025-01-01"), plasma("2026-01-05", {}, tracked=[ESR]),
             plasma("2026-02-05", {ESR: 0.01}),
             Entry(kind="lab", name="CA 15-3", date="2026-03-01",
                   details={"analyte": "CA 15-3", "value": 50.0, "unit": "U/mL", "low": None,
                            "high": 30.0}), cancer="lung")
    assert ctdna.triggers(f) == []
    assert ctdna.lead_lag(f)[0]["marker_date"] is None
    assert all(m["applies_to"] != "lung" for m in ctdna.methods())


def test_low_shedding_and_lead_lag():
    f = make(tissue("2024-03-20", PIK),
             plasma("2026-01-05", {}, tracked=[PIK, ESR]),
             plasma("2026-02-05", {ESR: 0.01}, tracked=[PIK, ESR]),
             Entry(kind="imaging", name="CT", date="2026-03-07",
                   details={"read": {"status": "progression", "new_sites": []}}),
             Entry(kind="lab", name="CA 15-3", date="2026-02-05",
                   details={"analyte": "CA 15-3", "value": 50.0, "unit": "U/mL", "low": None,
                            "high": 30.0}))
    shed = ctdna.low_shedding(f)
    assert [s["date"] for s in shed] == ["2026-01-05", "2026-02-05"]
    assert "ctdna:shedding:2026-01-05" in {x.key for x in ctdna.findings(f)}
    [lag] = ctdna.lead_lag(f)
    assert lag["progression_date"] == "2026-03-07" and lag["marker_date"] == "2026-02-05"
    assert "30 days before the imaging read" in lag["what"] and "on the same day as" in lag["what"]
    assert "not a validated lead time" in lag["caveat"]


def test_a_withdrawn_draw_and_an_earlier_version():
    f = make(plasma("2026-01-05", {}, tracked=[PIK]), plasma("2026-02-05", {PIK: 0.01}))
    assert calls(f, PIK) == ["not detected", "new"]
    later = add_version(f, withdraw=[f.entries[1].id], now=NOW)
    assert calls(later, PIK) == ["not detected"] and ctdna.alerts(later) == []
    grown = add_version(f, [plasma("2026-03-05", {PIK: 0.03})], now=NOW)
    assert calls(grown, PIK) == ["not detected", "new", "rising"]
    assert calls(grown.at(2), PIK) == ["not detected", "new"]


def test_hand_edited_odd_details_do_not_raise():
    odd = Entry(kind="sequencing", name="Odd", date="2026-01-05",
                details={"sample_type": "plasma", "variants": [], "panel": None,
                         "detection_limit": None, "tumor_fraction": None})
    plain = plasma("2026-02-05", {PIK: 0.01})
    f = make(odd, plain)
    # bypass the contract's checks the way a newer kit's file or a hand edit could
    weird = replace(f, entries=(
        replace(f.entries[0], details={"sample_type": "plasma", "variants": "x",
                                       "tracked": [1, None, {"gene": 3}], "panel": "PIK3CA",
                                       "detection_limit": "0.1", "tumor_fraction": "a"}),
        replace(f.entries[1], details={**f.entries[1].details,
                                       "variants": [{"gene": "PIK3CA", "change": "p.H1047R",
                                                     "vaf": "0.5", "alt": 3.5}, 7]})))
    for fn in (ctdna.series, ctdna.origins, ctdna.response, ctdna.triggers, ctdna.low_shedding,
               ctdna.lead_lag, ctdna.findings, ctdna.alerts, ctdna.summary):
        fn(weird)
    assert calls(weird, PIK) == ["coverage not stated", "detected"]


def test_the_workbench_registers_with_its_methods_sourced():
    wb = workbench.REGISTRY["ctdna"]
    assert wb.kinds == ("sequencing",) and wb.page == "app.views.ctdna:render"
    kinds = {m["source"].kind for m in wb.methods() if m["source"] is not None}
    assert kinds == {PLACEHOLDER, LITERATURE}
    assert any(m["applies_to"] == "breast" for m in wb.methods())
