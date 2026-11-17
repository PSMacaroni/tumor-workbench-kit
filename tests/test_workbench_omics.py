"""The omics workbench on hand-written synthetic files: every value here is made up."""

import time
from dataclasses import replace

import pytest

from tumorkit import workbench
from tumorkit.model import (
    EVIDENCE,
    HYPOTHESIS,
    INFERENCE,
    OBSERVED,
    OMICS_MAX_FEATURES,
    Entry,
    add_version,
    new_file,
)
from tumorkit.workbench import omics

# a made-up 12-gene, three-subtype centroid set: synthetic, not PAM50 or any published table
GENES = [f"G{i}" for i in range(1, 13)]
SYNTHETIC_CENTROIDS = {"Alpha": {g: float(12 - i) for i, g in enumerate(GENES)},
                       "Beta": {g: float(i) for i, g in enumerate(GENES)},
                       "Gamma": {g: float((5 * i) % 12) for i, g in enumerate(GENES)}}
NEAR_BETA = {g: 1.5 * i - 4 for i, g in enumerate(GENES)}
REF = {"name": "Synthetic reference cohort", "n": 100}


def om(layer, scale, values, date="2026-02-01", reference=None, **more):
    return Entry(kind="omics", name=f"{layer} ({scale})", date=date, workbench="omics",
                 details={"layer": layer, "scale": scale, "values": values,
                          "reference": reference, **more})


def make(*entries, cancer="breast", biomarkers=None):
    f = new_file("P-0001", "Synthetic omics patient", cancer, kind="synthetic",
                 profile={"biomarkers": biomarkers} if biomarkers else None)
    return add_version(f, entries, "omics") if entries else f


def keys(file):
    return [f.key for f in omics.findings(file)]


def test_it_is_registered_for_the_omics_kind():
    assert workbench.REGISTRY["omics"] is omics.WORKBENCH
    assert workbench.for_kind("omics") is omics.WORKBENCH


def test_layers_take_the_latest_dated_entry_and_follow_withdrawal_and_versions():
    f = make(om("rna", "tpm", {"A": 1}, date="2026-01-01"), om("rna", "tpm", {"A": 2}, date=None),
             om("rna", "tpm", {"A": 3}, date="2026-03-01"), om("protein", "log2", {"P": 1}))
    got = omics.layers(f)
    assert list(got) == ["rna", "protein"] and got["rna"].details["values"] == {"A": 3}
    later = add_version(f, withdraw=[got["rna"].id])
    assert omics.layers(later)["rna"].details["values"] == {"A": 1}
    assert omics.layers(later.at(1)) == {}
    undated = make(om("rna", "tpm", {"A": 2}, date=None))
    assert omics.layers(undated)["rna"].date is None


def test_no_omics_entry_gives_nothing_and_raises_nothing():
    f = make(cancer="breast", biomarkers={"ER": "positive"})
    assert omics.findings(f) == [] and omics.alerts(f) == []
    assert omics.summary(f) == {"headline": "No omics", "lines": [], "count": 0}
    assert omics.marker_lines(f) == [] and omics.methylation_lines(f) == []
    assert omics.immune(f)["why"] == "no RNA layer in this file"
    assert omics.search(f, "ESR1")["note"]


def test_set_scores_mean_z_against_a_reference_and_say_how_many_were_measured():
    e = om("rna", "z-score", {"A": 1.0, "B": 3.0, "C": -1.0}, reference=REF)
    s = omics.set_scores(e, {"ab": ["A", "B", "X", "Y"], "none": ("X",), "bad": "AB",
                             "dict": {"genes": ["C"]}})
    assert s["ab"]["score"] == round(4 / 2 ** 0.5, 3)  # Lee 2008: the sum over the root of n
    assert (s["ab"]["measured"], s["ab"]["of"]) == (2, 4)
    assert "combined z-score" in s["ab"]["method"] and s["ab"]["evidence"] == OBSERVED
    assert s["none"]["score"] is None and s["dict"]["score"] == -1.0
    assert "bad" not in s  # a string is not a gene list
    text = omics.set_text("ab", s["ab"])
    assert "2 of 4 genes measured (a score on part of the set)" in text


def test_set_scores_without_a_reference_are_within_sample_ranks():
    e = om("rna", "tpm", {"A": 10.0, "B": 20.0, "C": 30.0, "D": 30.0, "E": 0.0})
    s = omics.set_scores(e, {"top": ["C", "D"], "low": ["E"]})
    assert s["top"]["score"] == 87.5 and s["low"]["score"] == 0.0  # ties share their rank
    assert "no reference cohort" in s["top"]["method"]
    assert "tpm values" in s["top"]["method"]  # the scale is named
    z_no_ref = omics.set_scores(om("rna", "z-score", {"A": 1.0, "B": 2.0}), {"a": ["B"]})
    assert z_no_ref["a"]["score"] == 100.0  # z-scores with no cohort named are ranked too
    lower = omics.set_scores(om("rna", "tpm", {"a": 1.0, "b": 2.0}), {"s": ["B"]})
    assert lower["s"]["measured"] == 1  # names matched in any case
    twice = omics.set_scores(om("rna", "z-score", {"A": 1.0}, reference=REF), {"s": ["A", "a"]})
    assert (twice["s"]["measured"], twice["s"]["of"], twice["s"]["score"]) == (1, 1, 1.0)


def test_sets_are_not_scored_on_counts_other_or_beta():
    for scale in ("counts", "other", "beta"):
        s = omics.set_scores(om("rna", scale, {"A": 1.0, "B": 0.5}), {"s": ["A"]})["s"]
        assert s["score"] is None and s["method"] == f"not scored: scale {scale}"


def test_signed_scores_subtract_negative_members_and_count_them_from_the_top():
    e = om("protein", "z-score", {"A": 2.0, "B": 1.0}, reference=REF)
    s = omics.signed_scores(e, {"Synthetic signed set": {"members": {"A": 1, "B": -1, "X": 1}},
                                "odd": {"A": 2}})
    got = s["Synthetic signed set"]
    assert got["score"] == round(1 / 2 ** 0.5, 3) and (got["measured"], got["of"]) == (2, 3)
    assert "odd" not in s  # a sign other than 1 or -1 is not a member
    both = omics.signed_scores(e, {"s": {"A": 1, "a": -1, "B": 1}})["s"]
    assert (both["measured"], both["of"], both["left_out"]) == (1, 1, ["A"])
    assert both["score"] == 1.0  # B alone
    assert "A is listed with both signs and is left out" in omics.set_text("s", both)
    ranks = omics.signed_scores(om("protein", "log2", {"A": 1.0, "B": 2.0}), {"s": {"B": -1}})
    assert ranks["s"]["score"] == 0.0


def test_centroid_call_picks_the_nearest_centroid_and_skips_missing_genes():
    # MuFFLe++'s case, made deterministic: a tumor near Beta, plus a gene no centroid has
    x = {**NEAR_BETA, "G99": 5.0}
    call = omics.centroid_call(x, SYNTHETIC_CENTROIDS)
    assert call["call"] == "Beta" and list(call["cor"])[0] == "Beta"
    assert (call["genes"], call["of"], call["missing"]) == (12, 12, [])
    assert call["cor"]["Beta"] == 1.0
    assert call["margin"] == round(call["cor"]["Beta"] - sorted(call["cor"].values())[-2], 3)
    ten = omics.centroid_call({k: v for k, v in x.items() if k not in ("G1", "G2")},
                              SYNTHETIC_CENTROIDS)
    assert ten["call"] == "Beta" and ten["missing"] == ["G1", "G2"]
    nine = omics.centroid_call({g: NEAR_BETA[g] for g in GENES[:9]}, SYNTHETIC_CENTROIDS)
    assert nine["call"] is None and "9 of 12 centroid genes measured" in nine["why"]
    assert "placeholder" in nine["why"]
    assert omics.needed(50) == 25 and omics.needed(12) == 10  # half, or 10, the larger
    lower = omics.centroid_call({g.lower(): v for g, v in NEAR_BETA.items()}, SYNTHETIC_CENTROIDS)
    assert lower["call"] == "Beta"  # gene names matched in any case
    flat = omics.centroid_call(dict.fromkeys(GENES, 1.0), SYNTHETIC_CENTROIDS)
    assert flat["call"] is None and "do not vary" in flat["why"]
    nan = omics.centroid_call({**NEAR_BETA, "G1": float("nan")}, SYNTHETIC_CENTROIDS)
    assert nan["genes"] == 11
    for bad in ("x", None):
        assert omics.centroid_call(bad, SYNTHETIC_CENTROIDS) is None
    assert omics.centroid_call(x, {"Alpha": SYNTHETIC_CENTROIDS["Alpha"]}) is None
    assert omics.centroid_call(x, {"Alpha": "x", "Beta": None}) is None


def test_a_subtype_needs_z_scores_against_a_stated_cohort(monkeypatch):
    monkeypatch.setitem(omics.CENTROIDS, "breast", {"synthetic-12": {
        "centroids": SYNTHETIC_CENTROIDS, "source": "made up for this test"}})
    tpm = make(om("rna", "tpm", {g: i + 1.0 for i, g in enumerate(GENES)}))
    assert "z-scores against a stated reference" in omics.subtypes(tpm)[0]["why"]
    assert "omics:subtype:synthetic-12" not in keys(tpm)
    z = make(om("rna", "z-score", {k: v for k, v in NEAR_BETA.items() if k != "G1"},
                reference=REF))
    (f,) = [x for x in omics.findings(z) if x.key == "omics:subtype:synthetic-12"]
    assert f.evidence == INFERENCE and f.detail["call"] == "Beta" and "uncertainty_note" in f.detail
    assert (f.detail["genes"], f.detail["of"], f.detail["missing"]) == (11, 12, 1)
    assert "11 of 12 centroid genes; 1 not measured (G1)" in f.text
    assert omics.subtypes(make(om("protein", "log2", {"P": 1})))[0]["why"] == \
        "no RNA layer in this file"


def swapped(a, b):
    """Beta with two genes' values exchanged: a synthetic centroid that nearly matches it."""
    c = dict(SYNTHETIC_CENTROIDS["Beta"])
    c[a], c[b] = c[b], c[a]
    return c


def test_a_borderline_subtype_is_a_line_for_review_not_an_alert(monkeypatch):
    monkeypatch.setitem(omics.CENTROIDS, "breast", {"synthetic-12": {
        "centroids": {"Beta": SYNTHETIC_CENTROIDS["Beta"], "Delta": swapped("G1", "G2")},
        "source": "made up for this test"}})
    near = make(om("rna", "z-score", NEAR_BETA, reference=REF))  # Beta 1.00, Delta 0.99
    (s,) = omics.subtypes(near)
    assert s["call"] == "Beta" and s["borderline"]
    assert "borderline: under 0.1, a placeholder cutoff" in omics.subtype_text(s)
    assert omics.alerts(near) == []  # no alert rests on a placeholder cutoff
    assert [x["key"] for x in omics.review(near)] == ["omics:subtype:synthetic-12"]


def test_no_subtype_at_a_correlation_of_zero_or_at_a_tie():
    two = {k: SYNTHETIC_CENTROIDS[k] for k in ("Alpha", "Beta")}
    flat = omics.centroid_call({g: (i - 5.5) ** 2 for i, g in enumerate(GENES)}, two)
    assert flat["call"] is None
    assert flat["why"] == "the sample correlates with no centroid (best 0.00)"  # no -0.00
    text = omics.subtype_text({"scheme": "s", **flat})
    assert text.count("no call") == 1 and "-0.00" not in text
    tie = omics.centroid_call(NEAR_BETA, {"D1": swapped("G1", "G2"),
                                          "D2": swapped("G11", "G12")})
    assert tie["call"] is None and "a tie between D1 and D2" in tie["why"]
    assert any(m["source"] is omics.NO_CALL_SOURCE and "own guard" in m["rule"]
               for m in omics.methods())


def test_a_subtype_no_call_is_a_finding_after_the_calls_not_a_review_line(monkeypatch):
    monkeypatch.setitem(omics.CENTROIDS, "breast", {
        "tied": {"centroids": {"D1": swapped("G1", "G2"), "D2": swapped("G11", "G12")}},
        "called": {"centroids": SYNTHETIC_CENTROIDS}})
    f = make(om("rna", "z-score", NEAR_BETA, reference=REF))
    found = omics.findings(f)
    keys_ = [x.key for x in found]
    assert keys_[:2] == ["omics:subtype:called", "omics:subtype:tied"]
    tied = found[1]
    assert tied.evidence == INFERENCE and tied.detail["call"] is None
    assert "no call (a tie between D1 and D2" in tied.text
    assert omics.review(f) == []  # a no call is not a line for review
    assert tied.text in omics.summary(f)["lines"]


def test_disagreements_come_first_in_the_findings_the_card_and_the_summary():
    f = make(om("rna", "z-score", {"ESR1": -2.1, "PGR": 1.5}, reference=REF),
             om("protein", "log2", {"PR": 1.0}), om("methylation", "beta", {"ESR1": 0.6}),
             biomarkers={"ER": "positive", "PR": "positive", "HER2": "negative"})
    found = omics.findings(f)
    assert found[0].key == "omics:marker:ER:rna" and found[0].detail["status"] == omics.DISAGREE
    assert "omics:marker:ER:rna" in [x.key for x in found[:2]]  # the file overview's card
    assert omics.summary(f)["lines"][0] == found[0].text
    assert [x["key"] for x in omics.review(f)] == ["omics:marker:ER:rna"]
    assert found[-1].key.startswith("omics:layer:")  # layer descriptions after the lines


def test_a_marker_without_a_reference_is_shown_as_measured_and_not_compared():
    f = make(om("rna", "tpm", {"ESR1": 48.2, "PGR": 17.9}), om("protein", "log2",
                                                              {"ER-alpha": 1.2}),
             biomarkers={"ER": "positive", "PR": "positive", "HER2": "negative"})
    lines = omics.marker_lines(f)
    er = [x for x in lines if x["marker"] == "ER"]
    assert [x["layer"] for x in er] == ["rna", "protein"]
    assert all(x["status"] == omics.NO_COMPARISON and x["evidence"] == OBSERVED for x in lines)
    assert "no reference cohort is stated, so no percentile or cutoff" in er[0]["text"]
    assert "ER recorded positive in the profile, set in version 1" in er[0]["text"]
    assert "ESR1 RNA (sample of 2026-02-01) 48.2" in er[0]["text"]
    assert "ER-alpha protein (sample of 2026-02-01) 1.2" in er[1]["text"]  # matched loosely
    her2 = next(x for x in lines if x["marker"] == "HER2" and x["layer"] == "rna")
    assert "ERBB2 RNA (sample of 2026-02-01) not measured" in her2["text"]
    assert omics.alerts(f) == []


def test_a_marker_against_z_scores_agrees_or_disagrees_and_the_newest_report_wins():
    rna = om("rna", "z-score", {"ESR1": -1.8, "PGR": 1.4, "ERBB2": 0.2}, reference=REF)
    report = Entry(kind="pathology", name="Biopsy report", date="2026-01-20",
                   details={"text": "PR: negative.", "facts": [
                       {"name": "PR", "value": "negative", "sentence": "PR: negative."}]})
    f = make(rna, report, biomarkers={"ER": "positive", "PR": "positive", "HER2": "equivocal"})
    by = {x["marker"]: x for x in omics.marker_lines(f)}
    assert by["ER"]["status"] == omics.DISAGREE and by["ER"]["evidence"] == INFERENCE
    assert "PR recorded negative in Biopsy report (2026-01-20)" in by["PR"]["text"]
    assert by["PR"]["status"] == omics.DISAGREE and by["PR"]["recorded_date"] == "2026-01-20"
    assert "they disagree, for clinician review" in by["ER"]["text"]
    assert "a placeholder cutoff" in by["ER"]["text"]
    assert by["HER2"]["status"] == omics.NO_COMPARISON
    assert "not a positive or negative status" in by["HER2"]["text"]  # equivocal
    assert omics.alerts(f) == []  # a disagreement on a placeholder cutoff raises no alert
    agree = make(rna, biomarkers={"ER": "negative"})
    assert omics.marker_lines(agree)[0]["status"] == omics.AGREE


def test_gene_symbols_are_looked_up_in_any_case():
    f = make(om("rna", "tpm", {"esr1": 40.0, "gzma": 3.99, "prf1": 15.99}),
             om("methylation", "beta", {"brca1": 0.5}), biomarkers={"ER": "positive"})
    assert "ESR1 RNA (sample of 2026-02-01) 40" in omics.marker_lines(f)[0]["text"]
    assert omics.immune(f)["score"] == pytest.approx(8.0)
    brca1 = next(x for x in omics.methylation_lines(f) if x["gene"] == "BRCA1")
    assert brca1["beta"] == 0.5 and brca1["methylated"]


def test_markers_are_breast_data_only():
    f = make(om("rna", "z-score", {"ESR1": -2.0}, reference=REF), cancer="colorectal",
             biomarkers={"ER": "positive"})
    assert omics.marker_lines(f) == [] and omics.methylation_lines(f) == []


def test_methylation_lines_call_at_the_placeholder_and_read_rna_beside_them():
    meth = om("methylation", "beta", {"ESR1": 0.62, "BRCA1": 0.1, "RASSF1": 0.7, "GSTP1": 0.5})
    rna = om("rna", "z-score", {"ESR1": -1.5, "BRCA1": -1.2, "RASSF1": -2.0, "GSTP1": 0.3},
             reference=REF)
    by = {x["gene"]: x for x in omics.methylation_lines(make(meth, rna))}
    assert by["ESR1"]["status"] == omics.CONSISTENT and by["ESR1"]["evidence"] == HYPOTHESIS
    assert "does not prove" in by["ESR1"]["text"]
    assert "(low at 1 SD, a placeholder)" in by["ESR1"]["text"]
    assert by["GSTP1"]["status"] == omics.NOT_CONSISTENT
    assert by["BRCA1"]["status"] == omics.UNMETHYLATED and by["BRCA1"]["evidence"] == OBSERVED
    assert by["RASSF1"]["status"] == omics.NO_COMPARISON and "RASSF1A" in by["RASSF1"]["text"]
    assert "not measured" in by["CDKN2A"]["text"]
    no_ref = omics.methylation_lines(make(meth, om("rna", "tpm", {"ESR1": 3.0})))
    assert "no reference cohort" in no_ref[0]["text"] and no_ref[0]["status"] == \
        omics.NO_COMPARISON


def test_m_values_become_betas_and_another_scale_is_not_read():
    by = {x["gene"]: x for x in omics.methylation_lines(make(om("methylation", "m-value",
                                                                {"ESR1": 2.0, "BRCA1": -5000})))}
    assert by["ESR1"]["beta"] == pytest.approx(0.8) and by["ESR1"]["methylated"]
    assert by["BRCA1"]["beta"] == 0.0
    other = omics.methylation_lines(make(om("methylation", "other", {"ESR1": 2.0})))
    assert "not beta or M-value" in other[0]["text"]


def test_cytolytic_activity_on_tpm_and_log2_tpm_and_not_on_other_scales():
    tpm = omics.immune(make(om("rna", "tpm", {"GZMA": 3.99, "PRF1": 15.99})))
    assert tpm["score"] == pytest.approx(8.0) and tpm["evidence"] == INFERENCE
    assert "not called high or low" in tpm["text"]
    log = omics.immune(make(om("rna", "log2(tpm+1)", {"GZMA": 2.0, "PRF1": 4.0})))
    assert log["score"] == pytest.approx(((3.01) * (15.01)) ** 0.5, rel=1e-3)
    assert "defined on TPM" in omics.immune(make(om("rna", "z-score", {"GZMA": 1}),))["why"]
    few = omics.immune(make(om("rna", "tpm", {"GZMA": 3.0})))
    assert few["score"] is None and few["why"].startswith("1 of 2 genes")
    f = make(om("rna", "tpm", {"GZMA": 3.99, "PRF1": 15.99}))
    (cyt,) = [x for x in omics.findings(f) if x.key == "omics:immune:cytolytic"]
    assert cyt.evidence == INFERENCE and "uncertainty_note" in cyt.detail


def test_search_reads_every_word_at_word_starts_and_finds_values_by_name():
    f = make(om("methylation", "beta", {"ESR1": 0.62, "BRCA1": 0.1}),
             om("rna", "tpm", {"ESR1": 48.2}))
    assert any(h["kind"] == "value" and h["name"] == "ESR1" for h in
               omics.search(f, "esr1")["hits"])
    names = [h["name"] for h in omics.search(f, "methylated")["hits"]]
    assert "ESR1" in names and "BRCA1" not in names  # "unmethylated" is not "methylated"
    none = omics.search(f, "KRAS G12D")
    assert none["hits"] == [] and "sequencing workbench" in none["note"]
    assert omics.search(f, "x" * 10_000)["note"]  # a long query is cut, not a crash


def test_findings_keys_are_unique_labeled_and_the_summary_counts_entries():
    f = make(om("rna", "tpm", {"ESR1": 48.2, "GZMA": 3.0, "PRF1": 4.0}),
             om("methylation", "beta", {"ESR1": 0.62}), biomarkers={"ER": "positive"})
    found = omics.findings(f)
    assert len({x.key for x in found}) == len(found)
    assert all(x.evidence in EVIDENCE and x.workbench == "omics" for x in found)
    assert {"omics:layer:rna", "omics:layer:methylation", "omics:marker:ER:rna",
            "omics:methylation:ESR1", "omics:immune:cytolytic"} <= set(keys(f))
    s = omics.summary(f)
    assert s["count"] == 2 and s["headline"] == "RNA, methylation (2 layers)"
    assert all(m["source"].cite for m in omics.methods())
    assert any(m["source"].kind == "placeholder" for m in omics.methods())
    z_row = next(m for m in omics.methods() if m["source"] is omics.Z_CUT_SOURCE)
    assert "beside a methylated promoter" in z_row["rule"]
    layer = next(x for x in found if x.key == "omics:layer:rna")
    assert "reference cohort: none stated" in layer.text


def test_a_reference_on_values_that_are_not_z_scores_is_said_but_not_used():
    e = om("rna", "tpm", {"ESR1": 3.0}, reference=REF)
    assert omics.reference(e) is None and omics.stated_reference(e) == REF["name"]
    assert "is stated, but the values are on the tpm scale, so no cutoff is applied" in \
        omics.reference_text(e)
    z = om("rna", "z-score", {"ESR1": 3.0}, reference=REF)
    assert omics.reference_text(z) == f"z-scores relative to {REF['name']}"


def test_project_sets_score_on_the_rna_layer(monkeypatch):
    monkeypatch.setitem(omics.data.SETS, "general", {"Synthetic set": {
        "genes": ("A", "B", "C"), "source": "made up for this test"}})
    f = make(om("rna", "z-score", {"A": 1.0, "B": 2.0}, reference=REF))
    (s,) = [x for x in omics.findings(f) if x.key == "omics:set:Synthetic set"]
    assert s.detail == {"value": round(3 / 2 ** 0.5, 3), "measured": 2, "of": 3}
    assert "2 of 3" in s.text
    assert any(m["rule"] == "gene set Synthetic set" for m in omics.methods())


def test_hand_edited_details_and_non_finite_values_raise_nothing():
    good = make(om("rna", "tpm", {"ESR1": 1.0}), biomarkers={"ER": "positive"})
    odd = [{"layer": "rna", "values": "oops"}, {"layer": "rna", "scale": 5, "values": None},
           {"layer": "rna", "scale": "z-score", "reference": "cohort",
            "values": {"ESR1": float("nan"), "GZMA": float("inf"), 7: 1.0}},
           {"layer": "methylation", "scale": "beta", "values": {"ESR1": "0.5"}},
           {"layer": "dna", "values": {}}, "not a dict"]
    for d in odd:
        f = replace(good, entries=(replace(good.entries[0], details=d),))
        for fn in (omics.findings, omics.alerts, omics.summary, omics.marker_lines,
                   omics.methylation_lines, omics.immune, omics.subtypes):
            fn(f)
        omics.search(f, "ESR1")
    nan = replace(good, entries=(replace(good.entries[0], details={
        "layer": "rna", "scale": "tpm", "values": {"ESR1": float("nan")}}),))
    assert "not measured" in omics.marker_lines(nan)[0]["text"]
    profile_odd = make(om("rna", "tpm", {"ESR1": 1.0}), biomarkers={"ER": 5, "PR": ["x"]})
    assert "not recorded" in omics.marker_lines(profile_odd)[0]["text"]


def test_a_whole_transcriptome_entry_is_fast():
    values = {f"G{i}": float(i % 1000) for i in range(OMICS_MAX_FEATURES - 3)}
    values.update({"ESR1": 40.0, "GZMA": 3.0, "PRF1": 5.0})
    f = make(om("rna", "tpm", values), biomarkers={"ER": "positive"})
    t = time.perf_counter()
    omics.findings(f), omics.alerts(f), omics.summary(f), omics.search(f, "ESR1")
    omics.set_scores(f.entries[0], {"many": [f"G{i}" for i in range(0, 50_000, 7)]})
    assert time.perf_counter() - t < 10
