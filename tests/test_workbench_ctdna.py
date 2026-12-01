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
TP53 = ("TP53", "p.R175H")
NOW = "2026-01-01T00:00:00+00:00"
FORBIDDEN = ("switch", "recommend", "should", "consider", "candidate", "eligible", "benefit")


@pytest.fixture(autouse=True)
def registered():
    workbench.register(ctdna.WORKBENCH)


def plasma(date, found=None, tracked=None, limit=0.001, tf=None, depth=None, **extra):
    """A plasma draw: ``found`` maps (gene, change) to its allele fraction; ``tracked`` lists
    what was looked for (by default the found ones), each with ``depth`` when given."""
    found = found or {}
    tracked = list(found) if tracked is None else tracked
    details = {"sample": f"P {date}", "assay": "synthetic", "panel": None, "rejected": 0,
               "sample_type": "plasma", "detection_limit": limit, "tumor_fraction": tf,
               "tracked": [{"gene": g, "change": c} | ({"depth": depth} if depth else {})
                           for g, c in tracked],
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


def rows_of(file, pair):
    return [r for r in ctdna.series(file) if (r["gene"], r["change"]) == pair]


def every_word(file) -> str:
    parts = [f.text for f in ctdna.findings(file)] + [a.what + a.rule for a in ctdna.alerts(file)]
    parts += [str(t) for t in ctdna.triggers(file)] + [str(m) for m in ctdna.methods()]
    parts += [str(o) for o in ctdna.origins(file)] + [str(x) for x in ctdna.lead_lag(file)]
    return " ".join(parts).lower()


def band(file, metric="maximum allele fraction"):
    return [m for m in ctdna.response(file) if m["metric"] == metric]


def test_the_example_route_through_the_workbench():
    f = make(tx("Letrozole", "2024-07-01", "2026-03-09", intent="adjuvant"),
             tx("Fulvestrant with palbociclib", "2026-03-17"), tissue("2024-03-20", PIK))
    f, _ = ingest(f, ctdna_csv.read(ctdna_csv.EXAMPLE), "ctDNA", now=NOW)
    assert calls(f, PIK) == ["detected", "rising", "rising", "falling"]
    assert calls(f, ESR) == ["not detected", "not detected", "new", "falling"]
    rows = ctdna.series(f)
    assert [r["pointer"] for r in rows if r["pointer"]] == [f"C{n}" for n in range(1, 9)]
    assert rows[0]["therapy"] == ["Letrozole"]
    assert rows[0]["limit_source"] == "stated in the entry"
    keys = {x.key for x in ctdna.findings(f)}
    assert {"ctdna:PIK3CA:p.H1047R", "ctdna:ch:DNMT3A:p.R882H",
            "ctdna:trigger:ESR1:p.Y537S:e0006",
            "ctdna:mr:maximum-allele-fraction:e0007"} <= keys
    # adjuvant letrozole alone matches the trials' drug class only: a finding, no alert
    [t] = ctdna.triggers(f)
    assert t["class_match"] and not t["applies"]
    assert "not matched: no CDK4/6 inhibitor recorded with it; stated intent adjuvant" in t["what"]
    assert not any(a.key.startswith("ctdna:trigger") for a in ctdna.alerts(f))
    assert ctdna.summary(f)["count"] == 4
    words = every_word(f)
    for bad in FORBIDDEN:
        assert bad not in words, bad
    assert "no consensus" in words and "molecular response" in words


def test_no_plasma_sample():
    f = make(tissue("2024-03-20", PIK), tissue("2024-05-01", PIK, sample_type=""))
    assert ctdna.series(f) == [] and ctdna.findings(f) == [] and ctdna.alerts(f) == []
    assert ctdna.response(f) == [] and ctdna.triggers(f) == [] and ctdna.lead_lag(f) == []
    assert ctdna.summary(f) == {"headline": "No plasma (ctDNA) sample", "lines": [], "count": 0}


def test_one_draw_and_an_undated_draw_left_out():
    f = make(plasma("2026-01-05", {PIK: 0.01}), plasma(None, {ESR: 0.02}))
    assert [e.date for e in ctdna.draws(f)] == ["2026-01-05"]
    assert calls(f, PIK) == ["detected"] and calls(f, ESR) == []  # the undated draw is not read
    assert ctdna.response(f) == [] and ctdna.summary(f)["count"] == 1


def test_detection_at_a_stated_limit_and_not_found_below_it():
    f = make(plasma("2026-01-05", {PIK: 0.001}), plasma("2026-02-05", {}, tracked=[PIK]))
    rows = rows_of(f, PIK)
    assert [r["detected"] for r in rows] == [True, False]
    assert rows[1]["call"] == "not detected" and rows[1]["informative"]
    assert "below the stated detection limit" in rows[1]["rule"]
    assert "1 of 2 consecutive informative draws below the limit needed" in rows[1]["rule"]
    assert ctdna.at_least(0.7 / 100, 0.007)  # a value at the limit by rounding is at it


def vcf_like(date, vaf, limit=0.005):
    """A plasma entry as the variants route writes it: no tracked list, the variant found."""
    return Entry(kind="sequencing", name="Plasma VCF", date=date, workbench="ctdna",
                 details={"sample": "P", "assay": "vcf", "panel": None, "rejected": 0,
                          "sample_type": "plasma", "detection_limit": limit,
                          "variants": [{"gene": PIK[0], "change": PIK[1], "vaf": vaf}]})


def csv_draw(date, vaf, limit="0.005", baseline=None):
    head = b"date,gene,change,vaf,detected,detection_limit\n"
    rows = f"{date},PIK3CA,H1047R,{vaf},yes,{limit}\n"
    if baseline:
        rows = f"{baseline},PIK3CA,H1047R,0.01,yes,0.005\n" + rows
    r = ctdna_csv.read(head + rows.encode())
    assert not r.rejected
    return r.entries


@pytest.mark.parametrize("kind", ["vcf", "csv"])
def test_a_call_the_assay_made_below_its_stated_limit_is_never_inverted(kind):
    one = [vcf_like("2026-02-05", 0.003)] if kind == "vcf" else csv_draw("2026-02-05", 0.003)
    f = make(tissue("2024-03-20", PIK), *one)
    [r] = rows_of(f, PIK)
    assert r["detected"] and not r["informative"] and r["call"] == ctdna.BELOW_LIMIT
    assert "detected; reported at 0.3%, below the stated limit of 0.5%" in r["rule"]
    assert ctdna.state(r) == "0.3%, below the stated limit of 0.5%"
    assert ctdna.summary(f)["headline"].endswith("1 of 1 covered variants detected")
    two = ([vcf_like("2026-01-05", 0.01), vcf_like("2026-02-05", 0.003)] if kind == "vcf"
           else csv_draw("2026-02-05", 0.003, baseline="2026-01-05"))
    g = make(tx("Drug A", "2026-01-10"), tissue("2024-03-20", PIK), *two)
    assert calls(g, PIK) == ["detected", ctdna.BELOW_LIMIT]
    [m] = band(g)
    assert m["met"] == {} and m["band"].startswith("not computable")
    assert not any("clearance of 1" in n for n in m["notes"])
    assert ctdna.low_shedding(g) == [] and ctdna.shedding_unread(g) == []
    assert ctdna.alerts(g) == []
    # the report below the limit does not take a later detection's own call away: 1% to 2%
    h = make(*two, vcf_like("2026-03-05", 0.02, limit=0.001))
    assert calls(h, PIK)[-1] == "rising"
    assert "reported below the stated limit on 2026-02-05 (0.3%) in between" in \
        rows_of(h, PIK)[-1]["rule"]


def esr1_csv(*cells):
    """ESR1 draws from the CSV route at a 0.5% limit: each cell a vaf (or "" for not found)."""
    lines = [f"2026-0{m}-05,ESR1,Y537S,{v or '<0.5%'},{'yes' if v else 'no'},0.005"
             for m, v in enumerate(cells, start=1)]
    r = ctdna_csv.read(b"date,gene,change,vaf,detected,detection_limit\n"
                       + "\n".join(lines).encode())
    assert not r.rejected, r.rejected
    return r.entries


@pytest.mark.parametrize("cells,expected,alert", [
    (("", "0.003", "0.02"), ["not detected", ctdna.BELOW_LIMIT, "new"],
     "ctdna:ESR1:p.Y537S:new"),
    (("0.01", "0.003", "0.03"), ["detected", ctdna.BELOW_LIMIT, "rising"],
     "ctdna:ESR1:p.Y537S:rising")])
def test_a_report_below_the_limit_between_two_draws_keeps_the_later_call(cells, expected, alert):
    f = make(tx("Letrozole with palbociclib", "2025-01-01"), *esr1_csv(*cells))
    assert calls(f, ESR) == expected
    # "in between" two informative detections; "before it" when it is the first one
    where = "in between" if expected[0] == "detected" else "before it"
    assert f"reported below the stated limit on 2026-02-05 (0.3%) {where}" in \
        rows_of(f, ESR)[-1]["rule"]
    keys = {a.key for a in ctdna.alerts(f)}
    assert {alert, "ctdna:trigger:ESR1:p.Y537S"} <= keys
    assert [t["date"] for t in ctdna.triggers(f)] == ["2026-03-05"]


def test_a_report_below_the_limit_does_not_hide_a_draw_below_the_limit_before_it():
    # 1%, not detected, 0.3% reported below the limit, 3%: a return, not a rise from 1%
    f = make(tx("Letrozole with palbociclib", "2025-01-01"),
             *esr1_csv("0.01", "", "0.003", "0.03"))
    assert calls(f, ESR) == ["detected", "not detected", ctdna.BELOW_LIMIT, ctdna.REDETECTED]
    rule = rows_of(f, ESR)[-1]["rule"]
    assert "detected again after 1 informative draw(s) below the limit" in rule
    assert "reported below the stated limit on 2026-03-05 (0.3%) in between" in rule
    assert not any(a.key.endswith((":rising", ":new")) for a in ctdna.alerts(f))
    # the report is still named when a draw below the limit comes between it and the detection
    g = make(*esr1_csv("0.003", "", "0.01"))
    assert calls(g, ESR) == [ctdna.BELOW_LIMIT, "not detected", "new"]
    assert "reported below the stated limit on 2026-01-05 (0.3%) before it" in \
        rows_of(g, ESR)[-1]["rule"]
    h = make(*esr1_csv("0.01", "0.003", "", "0.03"))
    assert calls(h, ESR) == ["detected", ctdna.BELOW_LIMIT, "not detected", ctdna.REDETECTED]
    assert "reported below the stated limit on 2026-02-05 (0.3%) in between" in \
        rows_of(h, ESR)[-1]["rule"]
    # and it still ends a run toward cleared: two more draws below the limit are needed after it
    k = make(*esr1_csv("0.01", "", "0.003", "", ""))
    assert calls(k, ESR) == ["detected", "not detected", ctdna.BELOW_LIMIT, "not detected",
                             ctdna.CLEARED]


def test_two_samples_of_one_date_are_read_together():
    # one sample of the date does not find it, the other reports it below the limit: the draw
    # below the limit still counts, so the next detection is a return and not a rise from 1%
    f = make(tx("Letrozole with palbociclib", "2025-01-01"),
             plasma("2026-01-05", {ESR: 0.01}, limit=0.005),
             plasma("2026-02-05", {}, tracked=[ESR], limit=0.005),
             plasma("2026-02-05", {ESR: 0.003}, limit=0.005),
             plasma("2026-03-05", {ESR: 0.02}, limit=0.005))
    assert calls(f, ESR) == ["detected", "not detected", ctdna.BELOW_LIMIT, ctdna.REDETECTED]
    assert "reported below the stated limit on 2026-02-05 (0.3%) in between" in \
        rows_of(f, ESR)[-1]["rule"]
    assert not any(a.key.endswith((":rising", ":new")) for a in ctdna.alerts(f))
    # a sample is not called cleared on a date when another sample of that date reports it
    g = make(plasma("2026-01-05", {ESR: 0.01}, limit=0.005),
             plasma("2026-02-05", {}, tracked=[ESR], limit=0.005),
             plasma("2026-03-05", {}, tracked=[ESR], limit=0.005),
             plasma("2026-03-05", {ESR: 0.003}, limit=0.005))
    assert calls(g, ESR) == ["detected", "not detected", "not detected", ctdna.BELOW_LIMIT]
    rule = rows_of(g, ESR)[2]["rule"]
    assert "not called cleared: another sample of this date reports the variant" in rule
    assert "consecutive" not in rule  # no run toward cleared is claimed for this date


def test_a_value_is_not_said_twice_after_its_call():
    f = make(plasma("2026-01-05", {PIK: 0.01}, tracked=[PIK], limit=0.001),
             plasma("2026-02-05", {}, tracked=[PIK], limit=0.001))
    [x] = [x for x in ctdna.findings(f) if x.key == "ctdna:PIK3CA:p.H1047R"]
    assert "not detected on 2026-02-05 (<0.1%)" in x.text and "(not detected" not in x.text
    assert ctdna.summary(f)["lines"] == ["PIK3CA p.H1047R: not detected (<0.1%)"]
    # a detection with no allele fraction, and a report below the limit, each say it once
    g = make(plasma("2026-01-05", {PIK: None}, tracked=[PIK], limit=0.001))
    [x] = [x for x in ctdna.findings(g) if x.key == "ctdna:PIK3CA:p.H1047R"]
    assert "detected on 2026-01-05 (no allele fraction given)" in x.text
    h = make(plasma("2026-01-05", {PIK: 0.0005}, limit=0.001))
    assert ctdna.summary(h)["lines"] == [
        "PIK3CA p.H1047R: detected, below the stated limit (0.05%; the limit is 0.1%)"]


def test_an_intent_cut_inside_its_word_names_the_whole_word():
    intent = "given as part of the patient's planned neoadjuvant course"
    f = esr1_rise(tx("Letrozole with palbociclib", "2025-01-01", intent=intent))
    [t] = ctdna.triggers(f)
    assert not t["applies"] and "(…neoadjuvant…)" in t["what"] and "(…adjuvant…)" not in t["what"]


def test_with_no_stated_limit_a_reported_variant_is_detected_and_qualified():
    f = make(plasma("2026-01-05", {PIK: 0.0008}, limit=None),
             plasma("2026-02-05", {}, tracked=[PIK], limit=None),
             plasma("2026-03-05", {}, tracked=[PIK], limit=None))
    rows = rows_of(f, PIK)
    assert rows[0]["detected"] and rows[0]["call"] == "detected"
    assert "reported by the assay at 0.08%; below 0.1%, the kit's placeholder limit" in \
        rows[0]["rule"]
    assert [r["call"] for r in rows[1:]] == [ctdna.NOT_FOUND, ctdna.NOT_FOUND]
    assert not any(r["informative"] for r in rows[1:])  # never cleared
    finding = next(x for x in ctdna.findings(f) if x.key == "ctdna:PIK3CA:p.H1047R")
    assert "not found (no detection limit stated)" in finding.text
    assert "not detected" not in finding.text and "<0.1%" not in finding.text
    assert ctdna.low_shedding(f) == []
    g = make(tx("Drug A", "2026-01-10"), plasma("2026-01-05", {PIK: 0.01}, limit=None),
             plasma("2026-02-05", {}, tracked=[PIK], limit=None))
    assert band(g)[0]["band"].startswith("not computable")  # no MR100 from a missing limit


def test_too_few_reads_cannot_say_not_detected():
    f = make(plasma("2026-01-05", {PIK: 0.01}),
             plasma("2026-02-05", {}, tracked=[PIK], depth=40),
             plasma("2026-03-05", {}, tracked=[PIK], depth=5000))
    rows = rows_of(f, PIK)
    assert rows[1]["call"] == "not found: too few reads to exclude it (0 of 40)"
    assert not rows[1]["informative"] and "upper bound 8.76%" in rows[1]["rule"]
    assert rows[2]["call"] == "not detected"  # 0 of 5,000 excludes 0.1%: one draw below, not two


def test_not_on_the_assay_and_coverage_not_stated_are_never_not_detected():
    f = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {}, tracked=[ESR]),
             plasma("2026-03-05", {}, tracked=[]),
             plasma("2026-04-05", {}, tracked=[], panel=["PIK3CA"]))
    assert calls(f, PIK) == ["detected", "not on the assay", "coverage not stated",
                             "not detected"]
    finding = next(x for x in ctdna.findings(f) if x.key == "ctdna:PIK3CA:p.H1047R")
    assert "detected in 1 of 2 informative draws" in finding.text


def test_new_is_a_first_appearance_and_a_return_is_re_detected():
    f = make(plasma("2026-01-05", {}, tracked=[PIK]), plasma("2026-02-05", {PIK: 0.01}))
    assert calls(f, PIK) == ["not detected", "new"]
    assert [a.key for a in ctdna.alerts(f)] == ["ctdna:PIK3CA:p.H1047R:new"]
    g = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {}, tracked=[PIK]),
             plasma("2026-03-05", {PIK: 0.004}))
    assert calls(g, PIK) == ["detected", "not detected", "re-detected"]
    assert ctdna.alerts(g) == []
    h = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {}, tracked=[PIK]),
             plasma("2026-03-05", {}, tracked=[PIK]), plasma("2026-04-05", {PIK: 0.004}))
    assert calls(h, PIK) == ["detected", "not detected", "cleared", "re-detected"]


def test_rising_falling_and_stable_at_the_placeholder_ratios():
    f = make(*(plasma(f"2026-0{m}-05", {PIK: v}) for m, v in
               enumerate((0.01, 0.02, 0.01, 0.012, 0.006), start=1)))
    assert calls(f, PIK) == ["detected", "rising", "falling", "stable", "falling"]
    assert next(r for r in ctdna.series(f) if r["call"] == "rising")["ratio"] == 2.0
    [alert] = ctdna.alerts(make(plasma("2026-01-05", {PIK: 0.01}),
                                plasma("2026-02-05", {PIK: 0.03})))
    assert alert.key == "ctdna:PIK3CA:p.H1047R:rising" and alert.threshold.kind == PLACEHOLDER
    assert alert.evidence == OBSERVED and alert.trust == "weak"


@pytest.mark.parametrize("after,mr50,mr90,mr100", [
    (0.0051, False, False, False), (0.005, True, False, False), (0.001, True, True, False),
    (None, True, True, True)])
def test_molecular_response_bands_at_50_and_90_percent_and_clearance(after, mr50, mr90, mr100):
    later = plasma("2026-03-01", {PIK: after}) if after else plasma("2026-03-01", {},
                                                                    tracked=[PIK])
    f = make(tx("Drug A", "2026-02-01"), plasma("2026-01-05", {PIK: 0.01}), later)
    [m] = band(f)
    assert m["kind"] == "molecular response"
    assert m["met"] == {"MR50": mr50, "MR90": mr90, "MR100": mr100}
    assert m["source"].kind == LITERATURE and "no consensus" in m["band"]
    assert m["basis"].startswith("the last draw on or before the start of Line 1")


@pytest.mark.parametrize("bone_first", [False, True])
def test_the_baseline_is_counted_from_a_line_of_therapy_not_a_drug_given_alongside(bone_first):
    endocrine = tx("Letrozole with palbociclib", "2026-01-01")
    bone = tx("Denosumab", "2026-01-31")
    courses = (bone, endocrine) if bone_first else (endocrine, bone)
    f = make(*courses, plasma("2025-12-29", {PIK: 0.02}), plasma("2026-03-02", {PIK: 0.005}))
    [m] = band(f)
    assert m["baseline_date"] == "2025-12-29" and m["kind"] == "molecular response"
    assert "Line 1 (letrozole, palbociclib, 2026-01-01)" in m["basis"]
    assert "Denosumab" not in m["basis"]
    assert rows_of(f, PIK)[-1]["therapy"] == ["Letrozole with palbociclib",
                                              "Denosumab (given alongside)"]


def test_without_a_treatment_it_is_only_a_change_between_draws():
    f = make(plasma("2026-01-05", {PIK: 0.01}, tf=0.04), plasma("2026-02-05", {PIK: 0.001},
                                                                tf=0.01))
    for m in ctdna.response(f):
        assert m["kind"] == "change between draws" and m["met"] == {}
        assert "no molecular response is read" in m["band"] and "MR50" not in m["band"]
    [mr] = [x for x in ctdna.findings(f) if x.key.startswith("ctdna:mr:maximum")]
    assert mr.text.startswith("Change between draws") and "MR90" not in mr.text


def test_a_tumor_fraction_of_zero_without_treatment_is_only_a_change():
    f = make(plasma("2026-01-05", {PIK: 0.01}, tf=0.04), plasma("2026-02-05", {PIK: 0.02}, tf=0.0))
    [m] = band(f, "tumor fraction")
    assert m["kind"] == "change between draws" and "MR50" not in m["band"]
    assert m["band"].startswith("none estimated at the later draw; change between draws")


def test_a_tumor_fraction_of_zero_is_none_estimated_not_a_fall():
    f = make(tx("Drug A", "2026-01-10"), plasma("2026-01-05", {PIK: 0.01}, tf=0.04),
             plasma("2026-02-05", {PIK: 0.02}, tf=0.0))
    [m] = band(f, "tumor fraction")
    assert m["change_pct"] is None and m["met"] == {}
    assert "none estimated" in m["band"] and "not computable (the assay estimated none)" in m[
        "band"]
    text = next(x.text for x in ctdna.findings(f) if x.key.startswith("ctdna:mr:tumor"))
    assert "none estimated" in text and "-100" not in text
    g = make(tx("Drug A", "2026-01-10"), plasma("2026-01-05", {}, tracked=[PIK], tf=0.0),
             plasma("2026-02-05", {PIK: 0.02}, tf=0.01))
    assert band(g)[0]["band"].startswith("not computable: nothing detected at the baseline")
    assert band(g, "tumor fraction")[0]["band"].startswith("not computable")
    h = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-02-05", {ESR: 0.02}))
    assert band(h)[0]["band"].startswith("not computable: no tumor-picture variant")
    k = make(tx("Drug A", "2025-01-01"), plasma("2026-01-05", {PIK: 0.01}),
             plasma("2026-02-05", {PIK: 0.02}))
    assert ctdna.response(k) == []  # no draw before the treatment began


def test_variants_moving_the_other_way_and_the_clearance_count_are_shown():
    both = [PIK, ESR, TP53]
    f = make(tx("Drug A", "2026-01-10"),
             plasma("2026-01-05", {PIK: 0.02, TP53: 0.004}, tracked=both),
             plasma("2026-02-05", {PIK: 0.009, ESR: 0.009}, tracked=both))
    [m] = band(f)
    assert m["met"]["MR50"] and round(m["change_pct"]) == -55
    assert "variants moving the other way: ESR1 p.Y537S" in m["notes"]
    assert "clearance of 1 of 2 covered variants detected at baseline" in m["notes"]


def test_origin_tumor_matched_possible_ch_and_unconfirmed():
    f = make(tissue("2024-03-20", PIK, panel=["DNMT3A", "PIK3CA", "TP53"]),
             plasma("2026-01-05", {PIK: 0.01, CH: 0.01, ESR: 0.01, TP53: 0.01}))
    by = {o["gene"]: o for o in ctdna.origins(f)}
    assert by["PIK3CA"]["origin"] == "tumor-matched" and by["PIK3CA"]["in_picture"]
    assert by["DNMT3A"]["origin"] == "possible clonal hematopoiesis"
    assert not by["DNMT3A"]["in_picture"] and "was on the tumor's panel" in by["DNMT3A"]["why"]
    assert "would be needed to settle it" in by["DNMT3A"]["why"]
    assert by["ESR1"]["origin"] == "not in the tumor sequencing" and by["ESR1"]["in_picture"]
    assert "was not on the tumor's panel" in by["ESR1"]["why"]
    # MuFFLe++'s case: a non-CH gene missing from the tissue is not flagged as CH
    assert by["TP53"]["origin"] == "not in the tumor sequencing" and by["TP53"]["in_picture"]
    assert all(o["evidence"] == HYPOTHESIS for o in by.values())
    ch = next(x for x in ctdna.findings(f) if x.key == "ctdna:ch:DNMT3A:p.R882H")
    assert ch.evidence == HYPOTHESIS
    alone = make(plasma("2026-01-05", {CH: 0.01}))
    assert "no tumor sequencing" in ctdna.origins(alone)[0]["why"]


def test_the_flat_pattern_of_a_clonal_hematopoiesis_gene():
    f = make(*(plasma(f"2026-0{m}-05", {CH: v}) for m, v in
               enumerate((0.011, 0.012, 0.010), start=1)))
    [o] = ctdna.origins(f)
    assert o["flat"] and "flat across 3 draws" in o["pattern"]
    ch = next(x for x in ctdna.findings(f) if x.key == "ctdna:ch:DNMT3A:p.R882H")
    assert "flat across 3 draws" in ch.text
    g = make(*(plasma(f"2026-0{m}-05", {CH: v}) for m, v in
               enumerate((0.01, 0.02, 0.01), start=1)))
    assert not ctdna.origins(g)[0]["flat"]


def esr1_rise(*treatments, cancer="breast"):
    return make(*treatments, plasma("2026-01-05", {}, tracked=[ESR]),
                plasma("2026-02-05", {ESR: 0.01}), cancer=cancer)


def test_the_trigger_alerts_only_in_the_trials_situation():
    f = esr1_rise(tx("Letrozole with palbociclib", "2025-01-01", intent="palliative"))
    [t] = ctdna.triggers(f)
    assert t["applies"] and t["evidence"] == HYPOTHESIS
    assert t["on"] == ["Letrozole with palbociclib"]
    assert dict((a, r) for a, _, r in t["compare"])["Setting"] == "palliative"
    assert "also matched: a CDK4/6 inhibitor given with it" in t["what"]
    alert = next(a for a in ctdna.alerts(f) if a.key == "ctdna:trigger:ESR1:p.Y537S")
    assert alert.evidence == HYPOTHESIS and alert.threshold.kind == LITERATURE
    for bad in FORBIDDEN:
        assert bad not in every_word(f), bad
    for no_alert in (esr1_rise(tx("Letrozole", "2025-01-01")),  # no CDK4/6 inhibitor
                     esr1_rise(tx("Letrozole", "2025-01-01", intent="adjuvant"),
                               tx("Palbociclib", "2025-01-01", intent="adjuvant"))):
        [t] = ctdna.triggers(no_alert)
        assert t["class_match"] and not t["applies"] and "not matched" in t["what"]
        assert "the trials studied first-line advanced disease" in t["what"]
        assert not any(a.key.startswith("ctdna:trigger") for a in ctdna.alerts(no_alert))
    [t] = ctdna.triggers(esr1_rise(tx("Tamoxifen", "2025-01-01")))
    assert not t["class_match"] and "does not apply" in t["what"]


@pytest.mark.parametrize("intent", ["Adjuvant", "ADJUVANT", "neoadjuvant", "adjuvant endocrine"])
def test_any_stated_adjuvant_intent_excludes_the_trigger_alert(intent):
    f = esr1_rise(tx("Letrozole with palbociclib", "2025-01-01", intent=intent))
    [t] = ctdna.triggers(f)
    assert t["class_match"] and not t["applies"] and f"stated intent {intent}" in t["what"]
    assert not any(a.key.startswith("ctdna:trigger") for a in ctdna.alerts(f))


def test_a_long_intent_is_matched_on_its_full_text():
    long = "endocrine therapy after surgery, given in the adjuvant setting"
    f = esr1_rise(tx("Letrozole with palbociclib", "2025-01-01", intent=long))
    [t] = ctdna.triggers(f)
    assert not t["applies"] and long[:40] in t["what"] and long not in t["what"]
    assert not any(a.key.startswith("ctdna:trigger") for a in ctdna.alerts(f))
    # the cut hides the word that excluded it, so the text names that word
    assert f"stated intent {long[:40]}… (…adjuvant…)" in t["what"]


def test_a_variant_left_out_but_detected_makes_the_change_not_computable():
    f = make(tx("Drug A", "2026-01-10"),
             plasma("2026-01-05", {PIK: 0.01, ESR: 0.02}, limit=0.005),
             plasma("2026-02-05", {PIK: 0.003}, tracked=[PIK, ESR], limit=0.005))
    [m] = band(f)
    assert m["met"] == {} and m["change_pct"] is None and m["after"] is None
    assert "PIK3CA p.H1047R: detected, reported at 0.3%, below the stated limit of 0.5%" in \
        m["band"] and "no band is met" in m["band"]
    assert "clearance of 1 of 2 covered variants detected at baseline" in m["notes"]
    text = next(x.text for x in ctdna.findings(f) if x.key.startswith("ctdna:mr:maximum"))
    assert "-100" not in text and "0%" not in text.split("not computable")[0]


def test_the_finding_counts_reports_below_the_limit_apart():
    f = make(plasma("2026-01-05", {ESR: 0.003}, limit=0.005))
    [x] = [x for x in ctdna.findings(f) if x.key == "ctdna:ESR1:p.Y537S"]
    assert ("detected in 0 of 0 informative draws; reported below the stated limit in 1 draw"
            in x.text)


def test_no_intent_recorded_is_not_excluded_and_says_so():
    [t] = ctdna.triggers(esr1_rise(tx("Letrozole with palbociclib", "2025-01-01")))
    assert t["applies"] and "intent not stated (not excluded)" in t["what"]


def test_two_samples_on_the_latest_date_are_both_read_and_never_ordered():
    f = make(tx("Letrozole with palbociclib", "2025-01-01"),
             plasma("2026-01-05", {PIK: 0.01}, tracked=[PIK, ESR]),
             plasma("2026-02-05", {PIK: 0.03}, tracked=[PIK, ESR]),
             plasma("2026-02-05", {PIK: 0.002, ESR: 0.01}, tracked=[PIK, ESR]))
    assert calls(f, PIK) == ["detected", "rising", "falling"]  # each against 2026-01-05 only
    assert calls(f, ESR) == ["not detected", "not detected", "new"]
    keys = {a.key for a in ctdna.alerts(f)}
    assert {"ctdna:ESR1:p.Y537S:new", "ctdna:trigger:ESR1:p.Y537S"} <= keys
    rising = next(a for a in ctdna.alerts(f) if a.key == "ctdna:PIK3CA:p.H1047R:rising")
    assert "in the other sample of that date: falling (0.2%)" in rising.what
    later = add_version(f, [plasma("2026-03-05", {PIK: 0.01})], now=NOW)
    last = rows_of(later, PIK)[-1]
    assert last["call"] == "detected" and "(2 samples on 2026-02-05)" in last["rule"]
    head = ctdna.summary(f)["headline"]
    assert "(2 samples)" in head and "covered variant results detected" in head
    # one ESR1 variant new in both samples of the date: one new alert, one trigger alert
    both = make(tx("Letrozole with palbociclib", "2025-01-01"),
                plasma("2026-01-05", {}, tracked=[ESR]), plasma("2026-02-05", {ESR: 0.01}),
                plasma("2026-02-05", {ESR: 0.012}))
    keys = [a.key for a in ctdna.alerts(both)]
    assert keys == ["ctdna:ESR1:p.Y537S:new", "ctdna:trigger:ESR1:p.Y537S"]
    assert "in 2 samples of that date" in ctdna.alerts(both)[1].what
    same = make(plasma("2026-01-05", {PIK: 0.01}), plasma("2026-01-05", {PIK: 0.001}))
    assert ctdna.response(same) == []  # no baseline on the later draw's own date


def test_shedding_left_out_where_not_detected_cannot_be_said():
    f = make(tissue("2024-03-20", PIK), plasma("2026-01-05", {PIK: 0.01}),
             plasma("2026-02-05", {}, tracked=[PIK], limit=None))
    assert ctdna.low_shedding(f) == []
    [u] = ctdna.shedding_unread(f)
    assert u["what"] == ("2026-02-05: PIK3CA p.H1047R not found (no detection limit stated): "
                         "\"not detected\" cannot be said there")


def test_a_first_detection_after_a_draw_that_said_nothing():
    f = make(plasma("2026-01-05", {}, tracked=[PIK], limit=None), plasma("2026-02-05", {PIK: 0.01}))
    assert calls(f, PIK) == [ctdna.NOT_FOUND, "detected"]
    assert rows_of(f, PIK)[1]["rule"] == "detected at the first informative draw"


def test_another_cancer_has_no_triggers_and_no_marker():
    f = esr1_rise(tx("Letrozole", "2025-01-01"),
                  Entry(kind="lab", name="CA 15-3", date="2026-03-01",
                        details={"analyte": "CA 15-3", "value": 50.0, "unit": "U/mL",
                                 "low": None, "high": 30.0}), cancer="lung")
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
    keys = [x.key for x in ctdna.findings(f) if x.key.startswith("ctdna:shedding")]
    assert keys == [f"ctdna:shedding:{s['entry_id']}" for s in shed]
    [lag] = ctdna.lead_lag(f)
    assert lag["progression_date"] == "2026-03-07" and lag["marker_date"] == "2026-02-05"
    assert "30 days before the imaging read" in lag["what"] and "on the same day as" in lag["what"]
    assert lag["evidence"] == HYPOTHESIS and "in this one record" in lag["rests_on"]


def test_two_draws_on_one_date_and_two_triggered_changes_give_unique_keys():
    other = ("ESR1", "p.D538G")
    f = make(tx("Drug A", "2026-01-10"), tx("Letrozole with palbociclib", "2025-01-01"),
             plasma("2026-01-05", {PIK: 0.01}, tracked=[PIK, ESR, other]),
             plasma("2026-02-05", {PIK: 0.01, ESR: 0.01, other: 0.02}),
             plasma("2026-02-05", {PIK: 0.002}, assay="second"))
    keys = [x.key for x in ctdna.findings(f)]
    assert len(keys) == len(set(keys))
    alert_keys = [a.key for a in ctdna.alerts(f)]
    assert len(alert_keys) == len(set(alert_keys))


def test_a_withdrawn_draw_and_an_earlier_version():
    f = make(plasma("2026-01-05", {}, tracked=[PIK]), plasma("2026-02-05", {PIK: 0.01}))
    assert calls(f, PIK) == ["not detected", "new"]
    later = add_version(f, withdraw=[f.entries[1].id], now=NOW)
    assert calls(later, PIK) == ["not detected"] and ctdna.alerts(later) == []
    grown = add_version(f, [plasma("2026-03-05", {PIK: 0.03})], now=NOW)
    assert calls(grown, PIK) == ["not detected", "new", "rising"]
    assert calls(grown.at(2), PIK) == ["not detected", "new"]


def test_hand_edited_odd_details_do_not_raise():
    f = make(plasma("2026-01-05", {}), plasma("2026-02-05", {PIK: 0.01}))
    weird = replace(f, entries=(
        replace(f.entries[0], details={"sample_type": "plasma", "variants": "x",
                                       "tracked": [1, None, {"gene": 3}], "panel": "PIK3CA",
                                       "detection_limit": "0.1", "tumor_fraction": "a"}),
        replace(f.entries[1], details={**f.entries[1].details,
                                       "tracked": [{"gene": "PIK3CA", "change": "p.H1047R",
                                                    "depth": -4}],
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
