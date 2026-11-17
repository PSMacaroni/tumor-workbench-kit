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

# a made-up four-gene, three-subtype centroid set: synthetic, not PAM50 or any published table
SYNTHETIC_CENTROIDS = {"Alpha": {"G1": 2.0, "G2": 1.0, "G3": -1.0, "G4": -2.0},
                       "Beta": {"G1": -2.0, "G2": -1.0, "G3": 1.0, "G4": 2.0},
                       "Gamma": {"G1": 1.0, "G2": -2.0, "G3": 2.0, "G4": -1.0}}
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
    assert s["ab"]["score"] == 2.0 and (s["ab"]["measured"], s["ab"]["of"]) == (2, 4)
    assert "z-score averaging" in s["ab"]["method"] and s["ab"]["evidence"] == OBSERVED
    assert s["none"]["score"] is None and s["dict"]["score"] == -1.0
    assert "bad" not in s  # a string is not a gene list
    text = omics.set_text("ab", s["ab"])
    assert "2 of 4 genes measured (a score on part of the set)" in text


def test_set_scores_without_a_reference_are_within_sample_ranks():
    e = om("rna", "tpm", {"A": 10.0, "B": 20.0, "C": 30.0, "D": 30.0, "E": 0.0})
    s = omics.set_scores(e, {"top": ["C", "D"], "low": ["E"]})
    assert s["top"]["score"] == 87.5 and s["low"]["score"] == 0.0  # ties share their rank
    assert "no reference cohort" in s["top"]["method"]
    z_no_ref = omics.set_scores(om("rna", "z-score", {"A": 1.0, "B": 2.0}), {"a": ["B"]})
    assert z_no_ref["a"]["score"] == 100.0  # z-scores with no cohort named are ranked too


def test_signed_scores_subtract_negative_members_and_count_them_from_the_top():
    e = om("protein", "z-score", {"AKT_pS473": 2.0, "PTEN": 1.0}, reference=REF)
    s = omics.signed_scores(e, {"PI3K": {"members": {"AKT_pS473": 1, "PTEN": -1, "X": 1}},
                                "odd": {"AKT_pS473": 2}})
    assert s["PI3K"]["score"] == 0.5 and (s["PI3K"]["measured"], s["PI3K"]["of"]) == (2, 3)
    assert "odd" not in s  # a sign other than 1 or -1 is not a member
    ranks = omics.signed_scores(om("protein", "log2", {"A": 1.0, "B": 2.0}), {"s": {"B": -1}})
    assert ranks["s"]["score"] == 0.0


def test_centroid_call_picks_the_nearest_centroid_and_skips_missing_genes():
    # MuFFLe++'s case, made deterministic: a tumor near Beta with one gene not measured
    x = {"G1": -1.9, "G2": -1.2, "G3": 0.8, "G4": 2.1, "G9": 5.0}
    call = omics.centroid_call(x, SYNTHETIC_CENTROIDS)
    assert call["call"] == "Beta" and call["genes"] == 4 and list(call["cor"])[0] == "Beta"
    assert call["cor"]["Beta"] == 1.0
    assert call["margin"] == round(call["cor"]["Beta"] - sorted(call["cor"].values())[-2], 3)
    missing = omics.centroid_call({"G1": -1.9, "G2": -1.2, "G4": 2.1}, SYNTHETIC_CENTROIDS)
    assert missing["genes"] == 3
    for bad in ({"G1": 1.0, "G2": 2.0}, {"G1": 1, "G2": 1, "G3": 1, "G4": 1},
                {"G1": float("nan"), "G2": 1.0, "G3": 2.0}, "x", None):
        assert omics.centroid_call(bad, SYNTHETIC_CENTROIDS) is None
    assert omics.centroid_call(x, {"Alpha": SYNTHETIC_CENTROIDS["Alpha"]}) is None
    assert omics.centroid_call(x, {"Alpha": "x", "Beta": None}) is None


def test_a_subtype_needs_z_scores_against_a_stated_cohort(monkeypatch):
    monkeypatch.setitem(omics.CENTROIDS, "breast", {"synthetic-4": {
        "centroids": SYNTHETIC_CENTROIDS, "source": "made up for this test"}})
    tpm = make(om("rna", "tpm", {"G1": 1, "G2": 2, "G3": 3, "G4": 4}))
    assert "z-scores against a stated reference" in omics.subtypes(tpm)[0]["why"]
    assert "omics:subtype:synthetic-4" not in keys(tpm)
    z = make(om("rna", "z-score", {"G1": -1.9, "G2": -1.2, "G3": 0.8, "G4": 2.1}, reference=REF))
    (f,) = [x for x in omics.findings(z) if x.key == "omics:subtype:synthetic-4"]
    assert f.evidence == INFERENCE and f.detail["call"] == "Beta" and "uncertainty_note" in f.detail
    near = make(om("rna", "z-score", {"G1": 0.1, "G2": 0.9, "G3": -0.5, "G4": 0.4},
                   reference=REF))  # Alpha and Beta tie in rank correlation
    (a,) = omics.alerts(near)
    assert a.key == "omics:subtype:synthetic-4:borderline" and a.threshold.kind == "placeholder"
    assert omics.subtypes(make(om("protein", "log2", {"P": 1})))[0]["why"] == \
        "no RNA layer in this file"


def test_a_marker_without_a_reference_is_shown_as_measured_and_not_compared():
    f = make(om("rna", "tpm", {"ESR1": 48.2, "PGR": 17.9}), om("protein", "log2",
                                                              {"ER-alpha": 1.2}),
             biomarkers={"ER": "positive", "PR": "positive", "HER2": "negative"})
    lines = omics.marker_lines(f)
    er = [x for x in lines if x["marker"] == "ER"]
    assert [x["layer"] for x in er] == ["rna", "protein"]
    assert all(x["status"] == omics.NO_COMPARISON and x["evidence"] == OBSERVED for x in lines)
    assert "no reference cohort is stated, so no percentile or cutoff" in er[0]["text"]
    assert "ER-alpha protein 1.2" in er[1]["text"]  # the array's own name, matched loosely
    her2 = next(x for x in lines if x["marker"] == "HER2" and x["layer"] == "rna")
    assert "ERBB2 RNA not measured" in her2["text"]
    assert omics.alerts(f) == []


def test_a_marker_against_z_scores_agrees_or_disagrees_and_the_newest_report_wins():
    rna = om("rna", "z-score", {"ESR1": -1.8, "PGR": 1.4, "ERBB2": 0.2}, reference=REF)
    report = Entry(kind="pathology", name="Biopsy report", date="2026-01-20",
                   details={"text": "PR: negative.", "facts": [
                       {"name": "PR", "value": "negative", "sentence": "PR: negative."}]})
    f = make(rna, report, biomarkers={"ER": "positive", "PR": "positive", "HER2": "equivocal"})
    by = {x["marker"]: x for x in omics.marker_lines(f)}
    assert by["ER"]["status"] == omics.DISAGREE and by["ER"]["evidence"] == INFERENCE
    assert by["PR"]["status"] == omics.DISAGREE and "Biopsy report" in by["PR"]["text"]
    assert by["HER2"]["status"] == omics.NO_COMPARISON
    assert "not a positive or negative status" in by["HER2"]["text"]  # equivocal
    alert = next(a for a in omics.alerts(f) if a.key == "omics:marker:ER:rna:disagree")
    assert alert.evidence == INFERENCE and alert.trust == "weak"
    assert alert.threshold.kind == "placeholder" and alert.opens == ("omics", rna_id(f))
    assert "recommend" not in alert.what.lower()
    agree = make(rna, biomarkers={"ER": "negative"})
    assert omics.marker_lines(agree)[0]["status"] == omics.AGREE


def rna_id(f):
    return omics.layers(f)["rna"].id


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


def test_project_sets_score_on_the_rna_layer(monkeypatch):
    monkeypatch.setitem(omics.data.SETS, "general", {"Synthetic set": {
        "genes": ("A", "B", "C"), "source": "made up for this test"}})
    f = make(om("rna", "z-score", {"A": 1.0, "B": 2.0}, reference=REF))
    (s,) = [x for x in omics.findings(f) if x.key == "omics:set:Synthetic set"]
    assert s.detail == {"value": 1.5, "measured": 2, "of": 3} and "2 of 3" in s.text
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
