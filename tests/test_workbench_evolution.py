"""The evolution workbench: the cited table, the context it reads, the hypotheses a file raises,
the alerts (one per observation across the app), another cancer, versions, withdrawals and
hand-edited files. Every file here is synthetic and hand-written."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path

from tumorkit import drugs, synthetic, synthetic_cohort
from tumorkit.model import HYPOTHESIS, Entry, PatientFile, add_version, new_file
from tumorkit.workbench import evolution as ev
from tumorkit.workbench import evolution_table as table
from tumorkit.workbench import register

ROOT = Path(__file__).resolve().parents[1]
NOW = "2026-11-17T09:00:00+00:00"
# words that would make a line advice; "start" catches started and starts too
ADVICE = re.compile(r"\bshould\b|\bswitch(?:ed|ing)? to\b|\bstart|\brecommend|\bconsider\b"
                    r"|\badvis", re.I)
# PMID -> DOI as PubMed listed them on table.VERIFIED (typed again here, not read from the table)
PUBMED = {
    "31570896": "10.1038/s41588-019-0507-7", "24269135": "10.1016/j.ejca.2013.10.004",
    "24074787": "10.1016/j.breast.2013.07.005", "31118521": "10.1038/s41586-019-1056-z",
    "36183733": "10.1016/S1470-2045(22)00555-1", "40454637": "10.1056/NEJMoa2502929",
    "29236940": "10.1093/annonc/mdx784", "31594766": "10.1158/2159-8290.CD-18-0830",
    "22886769": "10.1002/ijc.27767", "27269946": "10.1200/JCO.2016.67.3061",
    "32025013": "10.1038/s41586-019-1907-7", "38244928": "10.1016/j.annonc.2024.01.003",
    "29360925": "10.1093/annonc/mdy025", "25409150": "10.1038/nature13948",
    "37982575": "10.1158/2159-8290.CD-22-1387", "28027327": "10.1371/journal.pmed.1002201",
    "30537512": "10.1016/j.ccell.2018.11.006", "25199759": "10.1200/JCO.2014.55.7876",
    "25559818": "10.1200/JCO.2014.55.2158", "32723837": "10.1158/1078-0432.CCR-19-3958",
    "30531871": "10.1038/s41588-018-0287-5", "30206110": "10.1158/2159-8290.CD-18-0264",
    "31591187": "10.1158/1078-0432.CCR-18-4044", "30205045": "10.1016/j.ccell.2018.08.008",
    "31768066": "10.1038/s41591-019-0652-7", "32864625": "10.1038/s43018-020-0047-1",
    "24185510": "10.1038/ng.2823", "26560360": "10.1126/scitranslmed.aac7551",
    "29315431": "10.1093/jnci/djx273", "22495314": "10.1038/nature10933",
    "24803582": "10.1158/1078-0432.CCR-13-2943", "24185512": "10.1038/ng.2822",
    "32245699": "10.1016/j.annonc.2020.02.008", "32404308": "10.1158/2159-8290.CD-19-1390",
    "31932695": "10.1038/s41588-019-0554-0", "26099045": "10.1038/nm.3886",
    "28810143": "10.1016/j.ccell.2017.07.005",
}


# --------------------------------------------------------------------------- builders

def make(*entries, cancer="breast", biomarkers=None) -> PatientFile:
    f = new_file("SYN-EVO-1", "Synthetic evolution test", cancer, kind="synthetic",
                 profile={"biomarkers": biomarkers} if biomarkers else None, now=NOW)
    return add_version(f, list(entries), "test", now=NOW) if entries else f


def seq(date, *variants, sample="S1", sample_type="tissue", **details) -> Entry:
    """A sequencing entry; each variant is (gene, change, alt, depth)."""
    vs = [{"gene": g, "change": c, "consequence": "", "vaf": alt / depth if depth else None,
           "alt": alt, "depth": depth} for g, c, alt, depth in variants]
    return Entry(kind="sequencing", name=f"Sequencing {sample}", date=date, details={
        "sample": sample, "assay": "synthetic panel", "variants": vs, "rejected": 0,
        "sample_type": sample_type, **details})


def rx(name, date, end=None, **details) -> Entry:
    return Entry(kind="treatment", name=name, date=date, end_date=end, details=details)


def doc(date, *facts) -> Entry:
    """A pathology report stating ``facts``: (name, value) pairs."""
    text = " ".join(f"{n} {v}." for n, v in facts)
    return Entry(kind="pathology", name="Pathology report", date=date, details={
        "doc_type": "Pathology report", "text": text,
        "facts": [{"name": n, "value": v, "sentence": f"{n} {v}.", "field": n.lower()}
                  for n, v in facts]})


def scan(date, *sites) -> Entry:
    return Entry(kind="imaging", name="CT chest", date=date, details={
        "read": {"status": "progression", "new_sites": list(sites), "set_aside": []}})


EVERY_GENE = (("ESR1", "p.Y537S"), ("ESR1", "p.F404L"), ("RB1", "p.R552*"), ("FAT1", "p.Q123*"),
              ("AKT1", "p.E17K"), ("PTEN", "p.R233*"), ("BRCA1", "p.E23fs"),
              ("ERBB2", "p.L755S"), ("NF1", "p.R1362*"), ("FGFR2", "p.N549K"),
              ("ARID1A", "p.Q372*"), ("TP53", "p.R175H"), ("PIK3CA", "p.H1047R"))


def every_row() -> PatientFile:
    """A breast file that raises every row of the table: ER positive, HER2 not stated (so the
    HER2-negative row is conditional), a drug of every class the table names, and one tissue
    sample after all of them holding a change in every gene."""
    return make(
        rx("Femara", "2025-01-10", intent="metastatic"), rx("Faslodex", "2025-03-01"),
        rx("Ibrance", "2025-03-01"), rx("alpelisib", "2025-05-01"),
        rx("olaparib", "2025-06-01"), scan("2025-01-05", "liver"),
        seq("2025-09-01", *[(g, c, 120, 400) for g, c in EVERY_GENE]),
        biomarkers={"ER": "positive (95%)", "PR": "positive"})


def texts(file) -> list[str]:
    return [f.text for f in ev.findings(file)] + [
        " ".join((a.what, a.rule, a.why_trust)) for a in ev.alerts(file)]


# --------------------------------------------------------------------------- the table

def test_every_row_has_verified_sources_and_the_words_it_needs():
    rows = table.TABLE["breast"]
    assert set(table.TABLE) == {"breast"} and len({r["id"] for r in rows}) == len(rows)
    for row in rows:
        assert row["support"] and row["seen_as"] and row["found_by"] and row["setting"], row["id"]
        for e in row["support"] + row["against"]:
            s = table.source(e["source"])
            assert re.fullmatch(r"\d{7,8}", s["pmid"]) and s["doi"].startswith("10.")
            assert e["says"].strip() and s["title"] and s["cite"], row["id"]
        assert row["fits"] in (None, "loss", "any", "review") or isinstance(row["fits"], tuple)
        assert row["fits"] is not None or row["not_read"], row["id"]
    held = [r for rows_ in table.HELD_ROWS.values() for r in rows_]
    used = {e["source"] for r in rows + held
            for e in r["support"] + r.get("context", []) + r["against"]}
    used |= {s for c in table.CONSTRAINTS for s in c["sources"]}
    assert used == set(table.SOURCES)  # no source cited without a row, none listed unused
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", table.VERIFIED)


def test_the_stored_pmid_and_doi_pairs_are_pubmeds():
    """Offline: each stored pair against the pairs PubMed listed on VERIFIED, typed again here."""
    assert {pmid: doi for _, _, pmid, doi, _ in table.SOURCES.values()} == PUBMED


def test_every_class_a_row_names_is_a_live_drug_class():
    live = set(drugs.CLASSES["general"])
    for row in table.TABLE["breast"]:
        assert set(row["under"]) <= live, row["id"]


def test_nothing_in_the_table_is_worded_as_advice():
    text = json.dumps(table.TABLE) + json.dumps(table.CONSTRAINTS)
    assert not ADVICE.search(text), ADVICE.search(text)


def test_docs_list_every_row_and_source():
    page = (ROOT / "docs" / "evolution.md").read_text(encoding="utf-8")
    for row in table.TABLE["breast"]:
        assert row["event"] in page, row["id"]
    for key, (_, _, pmid, doi, _) in table.SOURCES.items():
        assert pmid in page and doi in page, key


# --------------------------------------------------------------------------- hypotheses

def test_a_file_that_raises_every_row():
    hs = ev.hypotheses(every_row())
    assert {it["id"] for it in hs["items"]} == {r["id"] for r in table.TABLE["breast"]}
    assert hs["not_raised"] == [] and hs["evidence"] == HYPOTHESIS
    assert all(it["evidence"] == HYPOTHESIS and it["key"] == f"evo:{it['id']}"
               for it in hs["items"])
    by = {it["id"]: it for it in hs["items"]}
    assert any("letrozole (aromatase inhibitor) recorded from 2025-01-10" in w
               for w in by["esr1-ai"]["why"])  # Femara is read as letrozole
    seq_id = every_row().entries[-1].id
    assert by["esr1-ai"]["status"].startswith(
        f"rests on ESR1 p.Y537S, observed (Sequencing, {seq_id}): a change the sources name; "
        "a change in the gene: ESR1 p.F404L")
    assert by["rb1-cdk46"]["status"].endswith("whether it removes the gene's function is not "
                                              "judged")
    assert "a change in the gene: AKT1 p.E17K" in by["akt1-cdk46"]["status"]
    assert by["akt1-cdk46"]["seen"] == []  # the abstracts name no activating change
    assert by["esr1-fusion"]["status"].startswith("not read from the record")  # never a fusion
    assert by["brca-reversion"]["seen"] == []  # the first BRCA1 change is not a reversion
    assert by["metastatic-drivers"]["seen"] == []  # a metastasis sample is not read
    assert any("applies if HER2 negative" in w for w in by["metastatic-drivers"]["why"])
    assert any("hormone receptor positive: stated in the profile" in w
               for w in by["esr1-ai"]["why"])
    assert "pik3ca-her2" not in by  # held until its drug class is live


def test_a_finding_rests_on_an_observation_without_repeating_it():
    for x in ev.findings(every_row()):
        if x.evidence == HYPOTHESIS:
            assert "sample S1" not in x.text and "2025-09-01" not in x.text, x.text


def test_no_finding_or_alert_recommends_anything():
    files = [every_row()] + synthetic.build() + synthetic_cohort.build(15)
    for f in files:
        for t in texts(f):
            assert not ADVICE.search(t), (f.id, t)
    assert len(ev.alerts(every_row())) >= 7  # the check ran over real alert text


def test_the_ranking_puts_the_latest_matching_treatment_first():
    f = make(rx("letrozole", "2025-01-10"), rx("palbociclib", "2025-04-01"),
             biomarkers={"ER": "positive"})
    ids = [it["id"] for it in ev.hypotheses(f)["items"]]
    assert ids.index("rb1-cdk46") < ids.index("esr1-ai")  # palbociclib is the later course
    assert ids[-1] in ("er-loss", "her2-change", "metastatic-drivers")  # subtype alone


def test_a_receptor_negative_file_rules_rows_out_and_says_why():
    f = make(rx("letrozole", "2025-01-10"), biomarkers={"ER": "negative", "PR": "negative"})
    skipped = {s["id"]: s["reason"] for s in ev.hypotheses(f)["not_raised"]}
    assert "needs hormone receptor positive" in skipped["esr1-ai"]
    assert "hormone receptor negative (stated in the profile)" in skipped["metastatic-drivers"]
    assert "er-loss" not in skipped  # a conversion is read whatever the latest status


def test_a_report_that_states_a_receptor_twice_states_nothing():
    f = make(doc("2025-01-02", ("ER", "positive"), ("ER", "negative")),
             rx("letrozole", "2025-01-10"))
    ctx = ev.context(f)
    assert ctx["receptors"]["HR"] is None and ctx["receptor_from"]["HR"] == "not stated"
    assert any("states two values" in n and "not stating it" in n for n in ctx["receptor_notes"])
    by = {it["id"]: it for it in ev.hypotheses(f)["items"]}
    assert any(w == "applies if hormone receptor positive: not stated"
               for w in by["esr1-ai"]["why"])


def test_statements_read_together_that_disagree_settle_nothing():
    undated = make(doc(None, ("ER", "negative"), ("PR", "negative")),
                   biomarkers={"ER": "positive"})
    ctx = ev.context(undated)
    assert ctx["receptors"]["HR"] is None and ctx["receptor_from"]["HR"] == "conflicting statements"
    note = " ".join(ctx["receptor_notes"])
    assert "the profile states ER positive" in note and "ER negative" in note
    same_day = make(doc("2025-01-02", ("ER", "negative")), doc("2025-01-02", ("ER", "positive")))
    assert ev.context(same_day)["receptors"]["HR"] is None
    agree = make(doc("2025-01-02", ("ER", "positive")), biomarkers={"ER": "positive"})
    assert ev.context(agree)["receptors"]["HR"] is True


def test_a_dated_change_is_history_not_a_disagreement():
    f = make(doc("2024-01-05", ("ER", "positive"), ("PR", "positive")),
             doc("2025-06-01", ("ER", "negative"), ("PR", "negative")))
    ctx = ev.context(f)
    assert ctx["receptors"]["HR"] is False  # the latest dated statements
    assert any("history" in n and "latest dated statement is read" in n
               for n in ctx["receptor_notes"])
    by = {it["id"]: it for it in ev.hypotheses(f)["items"]}
    assert "the Documents page lists ER changing from positive" in by["er-loss"]["status"]
    assert ev.alerts(f) == []


def test_an_undated_profile_against_a_dated_report_is_a_disagreement():
    f = make(rx("letrozole", "2025-01-10"), seq("2025-06-01", ("ESR1", "p.Y537S", 50, 200)),
             doc("2024-03-06", ("ER", "positive")), biomarkers={"ER": "negative"})
    ctx = ev.context(f)
    assert ctx["receptors"]["HR"] is None
    assert ctx["receptor_from"]["HR"] == "conflicting statements"
    note = next(n for n in ev.hypotheses(f)["notes"] if "disagree" in n)  # shown on the page
    assert "the profile states ER negative" in note and "(2024-03-06) states ER positive" in note
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "esr1-ai")
    assert it["subtype"] == "unknown"
    assert all(a.trust == "weak" for a in ev.alerts(f))


def test_receptor_names_as_a_form_or_a_report_gives_them():
    f = make(doc("2025-01-02", ("HR", "positive"), ("HER2", "negative")))
    assert ev.context(f)["receptors"] == {"HR": True, "HER2": False}
    g = make(biomarkers={"ER status": "positive", "HER2/neu": "negative"})
    assert ev.context(g)["receptors"] == {"HR": True, "HER2": False}
    h = make(biomarkers={"Estrogen receptor:": "negative", "Progesterone receptor": "negative"})
    assert ev.context(h)["receptors"]["HR"] is False


def test_only_the_cited_esr1_hotspots_count_as_the_lbd_event():
    f = make(rx("letrozole", "2025-01-10"), seq("2025-06-01", ("ESR1", "p.P222S", 50, 200)),
             biomarkers={"ER": "positive"})
    by = {it["id"]: it for it in ev.hypotheses(f)["items"]}
    assert by["esr1-ai"]["seen"] == [] and by["esr1-ai"]["review"]
    assert "a change in the gene: ESR1 p.P222S" in by["esr1-ai"]["status"]
    assert ev.alerts(f) == []  # a line for review, never an alert
    g = make(rx("letrozole", "2025-01-10"), seq("2025-06-01", ("ESR1", "p.E537S", 50, 200)),
             biomarkers={"ER": "positive"})
    assert next(i for i in ev.hypotheses(g)["items"] if i["id"] == "esr1-ai")["seen"] == []


def test_a_treatment_named_by_brand_or_acronym_reads_as_its_drugs():
    f = make(rx("Ibrance + Faslodex", "2025-03-01"), rx("AC x4", "2024-06-01"),
             biomarkers={"ER": "positive"})
    by = {t["name"]: t for t in ev.context(f)["treatments"]}
    assert by["Ibrance + Faslodex"]["agents"] == ["palbociclib", "fulvestrant"]
    assert set(by["Ibrance + Faslodex"]["classes"]) == {"CDK4/6 inhibitor", "SERD"}
    assert by["AC x4"]["agents"] == ["doxorubicin", "cyclophosphamide"]
    ids = {it["id"] for it in ev.hypotheses(f)["items"]}
    assert {"rb1-cdk46", "esr1-serd"} <= ids and "esr1-ai" not in ids


def test_the_adjuvant_caveat_applies_to_an_adjuvant_course():
    def caveat(**details):
        f = make(rx("letrozole", "2025-01-10", **details), biomarkers={"ER": "positive"})
        it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "esr1-ai")
        return [a["applies_here"] for a in it["against"]]

    assert caveat(intent="Adjuvant") == [True, None]
    assert caveat(intent="neoadjuvant") == [False, None]  # not the adjuvant setting


def test_the_setting_is_read_against_the_first_new_site_on_imaging():
    f = make(scan("2025-03-01", "liver"), rx("letrozole", "2025-01-10"),
             rx("fulvestrant", "2025-04-01"))
    settings = {t["name"]: t["setting"] for t in ev.context(f)["treatments"]}
    assert settings == {"letrozole": ev.BEFORE, "fulvestrant": ev.AFTER}
    assert ev.context(f)["first_metastasis"]["sites"] == ["liver"]


def test_another_cancer_gets_no_hypothesis_and_the_page_says_why():
    f = make(rx("letrozole", "2025-01-10"), seq("2025-06-01", ("ESR1", "p.Y537S", 50, 200)),
             cancer="colorectal")
    hs = ev.hypotheses(f)
    assert hs["items"] == [] and hs["context"] is None
    assert "breast cancer only" in hs["notes"][0] and "colorectal" in hs["notes"][0]
    assert ev.alerts(f) == [] and not [x for x in ev.findings(f) if x.evidence == HYPOTHESIS]
    assert ev.summary(f)["headline"] == "No resistance table for colorectal cancer"


def test_a_file_with_nothing():
    f = make()
    assert ev.hypotheses(f)["notes"][0].startswith("No treatment recorded")
    assert ev.alerts(f) == [] and ev.dynamics(f) == []
    assert ev.summary(f)["count"] == len(ev.hypotheses(f)["items"])


def test_the_report_at_an_earlier_version_and_a_withdrawn_sample():
    f = make(rx("palbociclib", "2025-03-01"), biomarkers={"ER": "positive"})
    f = add_version(f, [seq("2025-09-01", ("RB1", "p.R552*", 120, 400))], "sequencing", now=NOW)
    assert [a.key for a in ev.alerts(f)] == ["evo:rb1-cdk46:RB1:p.R552*"]
    assert ev.alerts(f.at(2)) == []  # before the sample arrived
    seq_id = f.entries[-1].id
    gone = add_version(f, withdraw=[seq_id], event="withdrawn", now=NOW)
    by = {it["id"]: it for it in ev.hypotheses(gone)["items"]}
    assert by["rb1-cdk46"]["seen"] == [] and ev.alerts(gone) == []


def test_a_file_with_one_sample():
    f = make(seq("2025-09-01", ("TP53", "p.R175H", 100, 400)), biomarkers={"ER": "positive"})
    by = {it["id"]: it for it in ev.hypotheses(f)["items"]}
    assert by["tp53-subtype"]["seen"] and ev.alerts(f) == []  # no drug class: no alert


# --------------------------------------------------------------------------- alerts

def test_an_alert_is_an_observed_change_after_a_drug_of_its_class():
    alerts = ev.alerts(every_row())
    keyed = {a.key: a for a in alerts}
    assert "evo:esr1-serd:ESR1:p.Y537S" in keyed and "evo:rb1-cdk46:RB1:p.R552*" in keyed
    assert not any(k.startswith("evo:esr1-ai:") for k in keyed)  # Y537S once, by its latest row
    assert {k.split(":")[2] for k in keyed} == {"ESR1", "RB1", "FAT1", "PTEN", "NF1", "ARID1A"}
    assert len({(a.key.split(":")[2], a.key.split(":")[3]) for a in alerts}) == len(alerts)
    for a in alerts:
        assert a.evidence == HYPOTHESIS and a.consequence == 2 and a.trust in ("weak", "moderate")
        assert a.threshold.kind == "literature" and "PMID" in a.threshold.cite
        assert "for clinician review" in a.what and a.opens[0] == "evolution"
    assert keyed["evo:rb1-cdk46:RB1:p.R552*"].trust == "moderate"  # strength 2, HR positive
    assert keyed["evo:fat1-cdk46:FAT1:p.Q123*"].trust == "weak"  # clinical cohorts


def test_tissue_esr1_after_an_aromatase_inhibitor_is_alerted_here_once():
    """No other page alerts it (Sequencing's watch list raises no alert, ctDNA reads plasma)."""
    f = make(rx("letrozole + palbociclib", "2025-01-10"),
             seq("2025-06-01", ("ESR1", "p.Y537S", 50, 200)), biomarkers={"ER": "positive"})
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "esr1-ai")
    assert it["watch"] and all("Bidard" in w for w in it["watch"])
    assert it["called_elsewhere"] == []
    assert [a.key for a in ev.alerts(f)] == ["evo:esr1-ai:ESR1:p.Y537S"]


def test_silent_intronic_and_unknown_changes_are_not_seen():
    for change, consequence in (("p.R552=", ""), ("c.1215+5G>A", ""), ("p.?", ""),
                                ("p.R552*", "synonymous_variant"), ("c.100-30C>T", "Intron")):
        e = seq("2025-09-01", ("RB1", change, 120, 400))
        e.details["variants"][0]["consequence"] = consequence  # an entry not yet in a file
        f = make(rx("palbociclib", "2025-03-01"), e, biomarkers={"ER": "positive"})
        it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "rb1-cdk46")
        assert it["seen"] == [] and it["review"] == [] and ev.alerts(f) == [], change


def test_a_missense_change_is_a_line_for_review_and_a_splice_change_is_the_event():
    def rb1(change, consequence=""):
        e = seq("2025-09-01", ("RB1", change, 120, 400))
        e.details["variants"][0]["consequence"] = consequence
        return make(rx("palbociclib", "2025-03-01"), e, biomarkers={"ER": "positive"})

    f = rb1("p.R552Q", "missense_variant")
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "rb1-cdk46")
    assert it["review"] and not it["seen"] and ev.alerts(f) == []
    assert "whether it is the event described is not judged" in it["status"]
    for change, consequence in (("c.1215+1G>A", ""), ("c.1654C>T", "stop_gained"),
                                ("p.K103Nfs*5", ""), ("c.940-2A>G", "Splice_Site")):
        assert [a.key.split(":")[3] for a in ev.alerts(rb1(change, consequence))] == [change]


def test_a_plasma_value_ctdna_sets_aside_is_not_seen():
    f = make(rx("palbociclib", "2025-03-01"),
             seq("2025-09-01", ("RB1", "p.R552*", 3, 1000), sample="P1", sample_type="plasma",
                 detection_limit=0.01), biomarkers={"ER": "positive"})
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "rb1-cdk46")
    assert it["seen"] == [] and ev.alerts(f) == []


def test_a_plasma_variant_ctdna_calls_new_stays_ctdnas_at_every_version():
    track = {"tracked": [{"gene": "RB1", "change": "p.R552*"}], "detection_limit": 0.005}
    f = make(rx("palbociclib", "2025-03-01"), biomarkers={"ER": "positive"})
    f = add_version(f, [seq("2025-04-01", sample="P0", sample_type="plasma", **track)], "P0",
                    now=NOW)
    f = add_version(f, [seq("2025-06-01", ("RB1", "p.R552*", 30, 1000), sample="P1",
                            sample_type="plasma", **track)], "P1", now=NOW)
    f = add_version(f, [seq("2025-08-01", ("RB1", "p.R552*", 32, 1000), sample="P2",
                            sample_type="plasma", **track)], "P2", now=NOW)
    from tumorkit.workbench import ctdna
    assert any(a.key.startswith("ctdna:RB1:p.R552*:new") for a in ctdna.alerts(f.at(4)))
    assert not any(a.key.startswith("ctdna:RB1:p.R552*:new") for a in ctdna.alerts(f))
    for n in (2, 3, 4, 5):
        assert ev.alerts(f.at(n)) == [], n
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "rb1-cdk46")
    assert it["called_elsewhere"] == [
        "RB1 p.R552*: the ctDNA page called it new on 2025-06-01, so it is that page's to alert "
        "(its alert shows while that draw is the latest)"]  # once, not once per draw
    # with no earlier informative draw, ctDNA's first call is "detected", not new: alerted here
    g = make(rx("palbociclib", "2025-03-01"),
             seq("2025-06-01", ("RB1", "p.R552*", 30, 1000), sample="P1", sample_type="plasma",
                 detection_limit=0.005), biomarkers={"ER": "positive"})
    assert [a.key for a in ev.alerts(g)] == ["evo:rb1-cdk46:RB1:p.R552*"]


def test_a_sample_on_the_drugs_start_day_is_the_baseline():
    f = make(rx("palbociclib", "2025-03-01"), seq("2025-03-01", ("RB1", "p.R552*", 120, 400)),
             biomarkers={"ER": "positive"})
    assert ev.alerts(f) == []


def test_a_single_f404_change_is_not_the_compound_event():
    def esr1(*changes):
        return make(rx("fulvestrant", "2025-03-01"),
                    seq("2025-09-01", *[("ESR1", c, 100, 400) for c in changes]),
                    biomarkers={"ER": "positive"})
    alone = next(i for i in ev.hypotheses(esr1("p.F404L"))["items"] if i["id"] == "esr1-f404")
    assert alone["seen"] == [] and alone["review"]
    both = next(i for i in ev.hypotheses(esr1("p.F404L", "p.E380Q"))["items"]
                if i["id"] == "esr1-f404")
    assert [o["change"] for o in both["seen"]] == ["p.F404L"]
    assert "not read from the record" in both["seen_as"]  # cis is not read


def test_a_row_with_a_drug_class_is_never_raised_without_a_course_of_it():
    f = make(seq("2025-09-01", ("RB1", "p.R552*", 120, 400), ("PIK3CA", "p.H1047R", 90, 400)),
             biomarkers={"ER": "positive", "HER2": "positive"})
    hs = ev.hypotheses(f)
    raised = {it["id"] for it in hs["items"]}
    assert not raised & {r["id"] for r in table.TABLE["breast"] if r["under"]}
    skipped = {s["id"]: s["reason"] for s in hs["not_raised"]}
    assert "no treatment recorded, and none is assumed" in skipped["rb1-cdk46"]


TRACK = {"tracked": [{"gene": "RB1", "change": "p.R552*"}], "detection_limit": 0.005}


def plasma(day, alt, name):
    variants = [("RB1", "p.R552*", alt, 1000)] if alt else []
    return seq(day, *variants, sample=name, sample_type="plasma", **TRACK)


def walk(*steps):
    """A file built version by version: palbociclib, then each step's entries."""
    f = make(rx("palbociclib", "2025-03-01"), biomarkers={"ER": "positive"})
    for e in steps:
        f = add_version(f, [e], "step", now=NOW)
    return f


def test_walk_one_detected_then_rising_then_stable():
    """Evolution alerts the first plasma detection at every version; ctDNA adds its rise."""
    from tumorkit.workbench import ctdna
    f = walk(plasma("2025-04-01", 10, "P1"), plasma("2025-06-01", 30, "P2"),
             plasma("2025-08-01", 30, "P3"))
    for n, rising in ((3, False), (4, True), (5, False)):
        at = f.at(n)
        assert [a.key for a in ev.alerts(at)] == ["evo:rb1-cdk46:RB1:p.R552*"], n
        assert ev.alerts(at)[0].opens[1] == f.entries[1].id  # the first detection, P1
        live = {a.key.split(":")[3] for a in ctdna.alerts(at) if a.key.startswith("ctdna:RB1")}
        assert ("rising" in live) is rising, n


def test_walk_two_tissue_then_plasma_then_tissue():
    """Tissue before the drug without the change, a first plasma detection ctDNA does not call
    new, then later tissue with it: evolution alerts from the plasma detection on."""
    from tumorkit.workbench import sequencing
    f = walk(seq("2025-02-01", ("TP53", "p.R175H", 100, 400), sample="T0"),
             seq("2025-05-01", ("RB1", "p.R552*", 20, 1000), sample="P1", sample_type="plasma",
                 detection_limit=0.005),
             seq("2025-09-01", ("RB1", "p.R552*", 120, 400), sample="T2"))
    assert ev.alerts(f.at(3)) == []
    for n in (4, 5):
        assert [a.key for a in ev.alerts(f.at(n))] == ["evo:rb1-cdk46:RB1:p.R552*"], n
    assert any(s["gene"] == "RB1" for s in sequencing.first_seen_later(f))  # its own call too


def test_a_change_sampled_before_the_course_is_not_the_event():
    f = make(rx("palbociclib", "2025-03-01"), seq("2025-02-01", ("RB1", "p.R552*", 120, 400)),
             biomarkers={"ER": "positive"})
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "rb1-cdk46")
    assert it["seen"] == [] and it["review"] == [] and it["before"]
    assert ("seen on 2025-02-01, before the course began (a sample on its first day is the "
            "baseline): not the event this row describes") in it["status"]
    finding = next(x for x in ev.findings(f) if x.key == "evo:rb1-cdk46")
    assert "before the course began" in finding.text and f.entries[1].id in finding.entry_ids
    assert ", 1 with the change seen before the course began" in ev.summary(f)["headline"]


def test_a_copy_number_event_sequencing_does_not_alert_is_alerted_here():
    def cn(drug, gene, call):
        return make(rx(drug, "2025-03-01"),
                    seq("2025-09-01", copy_number=[{"gene": gene, "copies": None, "call": call}],
                        ploidy=2.0), biomarkers={"ER": "positive"})
    assert [a.key for a in ev.alerts(cn("palbociclib", "FAT1", -2))] == [
        "evo:fat1-cdk46:FAT1:deep deletion"]
    assert [a.key for a in ev.alerts(cn("letrozole", "FGF3", 2))] == [
        "evo:fgfr-endocrine:FGF3:amplification"]
    pten = cn("alpelisib", "PTEN", -2)  # a breast pathway gene: the Sequencing page's
    it = next(i for i in ev.hypotheses(pten)["items"] if i["id"] == "pten-loss")
    assert ev.alerts(pten) == []
    assert "alerted PTEN deep deletion when it entered the record" in it["called_elsewhere"][0]
    fgfr = next(i for i in ev.hypotheses(cn("letrozole", "FGF3", 2))["items"]
                if i["id"] == "fgfr-endocrine")
    assert "a copy-number call the row names" in fgfr["status"] and "not judged" not in \
        fgfr["status"]


def test_copy_number_ownership_is_decided_when_the_event_entered_the_record():
    deletion = seq("2025-09-01", copy_number=[{"gene": "FAT1", "copies": None, "call": -2}],
                   ploidy=2.0)
    f = walk(deletion)  # version 3: Sequencing does not alert FAT1, so this page does
    key = "evo:fat1-cdk46:FAT1:deep deletion"
    assert [a.key for a in ev.alerts(f)] == [key]
    g = add_version(f, [seq("2025-10-01", ("FAT1", "p.R100Q", 50, 200), sample="S2")],
                    "a FAT1 variant", now=NOW)  # now FAT1 is one of that page's genes
    from tumorkit.workbench import sequencing
    assert any(a.key == "seq:cn:FAT1:-2" for a in sequencing.alerts(g))
    assert [a.key for a in ev.alerts(g)] == [key]  # a later version moves nothing
    it = next(i for i in ev.hypotheses(g)["items"] if i["id"] == "fat1-cdk46")
    assert any("also alerts FAT1 deep deletion now" in x for x in it["called_elsewhere"])
    # a gene of that page's interest at the first detection is its at every version
    pten = walk(seq("2025-09-01", copy_number=[{"gene": "PTEN", "copies": None, "call": -2}],
                    ploidy=2.0), rx("alpelisib", "2025-04-01"))
    for n in range(3, len(pten.versions) + 1):
        assert not any(a.key.startswith("evo:pten-loss") for a in ev.alerts(pten.at(n))), n


def test_written_forms_of_a_stop_and_unknown_consequences():
    for change, cons in (("p.R552Ter", ""), ("p.(R552*)", ""), ("p.R552X", ""),
                         ("p.(K6fs)", ""), ("p.R552*", "nonsense")):
        assert ev.change_effect({"change": change, "consequence": cons}) == "loss", change
    assert ev.change_effect({"change": "p.Y537S", "consequence": "missense"}) == "altering"
    assert ev.change_effect({"change": "p.(Y537S)", "consequence": ""}) == "altering"


def test_a_row_names_what_it_reads_in_its_entry_ids_and_once_per_change():
    f = make(rx("letrozole", "2025-01-10"),
             seq("2025-02-01", ("ESR1", "p.Y537S", 50, 200), sample="S1"),
             seq("2025-06-01", ("ESR1", "p.Y537S", 70, 200), sample="S2"),
             biomarkers={"ER": "positive"})
    ids = [e.id for e in f.entries if e.kind == "sequencing"]
    by = {x.key: x for x in ev.findings(f)}
    for key in ("evo:metastatic-drivers", "evo:esr1-fusion"):
        assert set(ids) <= set(by[key].entry_ids), key
        assert by[key].text.count("ESR1 p.Y537S") == 1
        assert f"(Sequencing, {ids[0]}, {ids[1]})" in by[key].text


def test_the_f404_partner_is_named_as_the_change_the_row_needs():
    f = make(rx("fulvestrant", "2025-03-01"),
             seq("2025-09-01", ("ESR1", "p.F404L", 100, 400), ("ESR1", "p.Y537S", 90, 400)),
             biomarkers={"ER": "positive"})
    it = next(i for i in ev.hypotheses(f)["items"] if i["id"] == "esr1-f404")
    assert "the activating change the row needs beside it: ESR1 p.Y537S" in it["status"]
    assert "a change in the gene" not in it["status"]


def test_a_course_with_no_drug_read_does_not_overclaim():
    f = make(rx("Study drug X", "2025-03-01", line=1), biomarkers={"ER": "positive"})
    skipped = {s["id"]: s["reason"] for s in ev.hypotheses(f)["not_raised"]}
    assert skipped["rb1-cdk46"].endswith("no course names a drug of this class")


def test_no_first_detection_is_alerted_by_evolution_and_by_the_page_that_owns_it():
    """Over every registered workbench: each evolution alert opens the change's first detection,
    and the page that owns such a detection does not call it (Sequencing's first seen in a later
    sample, ctDNA's new on that draw, Sequencing's copy-number alert for that gene and call)."""
    from tumorkit import workbench
    from tumorkit.workbench import ctdna, genome, sequencing

    track = TRACK
    probes = [
        every_row(),
        make(rx("letrozole + palbociclib", "2025-01-10"),
             seq("2025-06-01", ("ESR1", "p.Y537S", 50, 200)), biomarkers={"ER": "positive"}),
        make(rx("palbociclib", "2025-03-01"),
             seq("2025-04-01", sample="P0", sample_type="plasma", **track),
             seq("2025-06-01", ("RB1", "p.R552*", 30, 1000), sample="P1", sample_type="plasma",
                 **track),
             seq("2025-09-01", ("RB1", "p.R552*", 120, 400), sample="T1"),
             biomarkers={"ER": "positive"}),
        make(rx("palbociclib", "2025-03-01"), seq("2025-02-01", ("TP53", "p.R175H", 100, 400)),
             seq("2025-09-01", ("RB1", "p.R552*", 120, 400), sample="S2"),
             biomarkers={"ER": "positive"}),
        walk(plasma("2025-04-01", 10, "P1"), plasma("2025-06-01", 30, "P2")),
        make(rx("palbociclib", "2025-03-01"),
             seq("2025-09-01", copy_number=[{"gene": "FAT1", "copies": None, "call": -2},
                                            {"gene": "PTEN", "copies": None, "call": -2}],
                 ploidy=2.0), biomarkers={"ER": "positive"}),
    ] + synthetic.build()
    checked = 0
    for f in probes:
        alerts = {key: wb.alerts(f) for key, wb in workbench.load_all().items()}
        later = {(s["gene"], s["change"], s["entry_id"]) for s in sequencing.first_seen_later(f)}
        new = {(r["entry_id"], r["gene"], r["change"]) for r in ctdna.series(f)
               if r["call"] == ctdna.NEW}
        cn_alerted = {tuple(a.key.split(":")[2:4]) for a in alerts["sequencing"]
                      if a.key.startswith("seq:cn:")}
        obs = ev.context(f)["drivers"] if f.cancer in table.TABLE else {}
        for a in alerts.get("evolution", []):
            _, _, g, c = a.key.split(":", 3)
            entry = a.opens[1]
            if c in genome.CALLS.values():  # a copy-number event
                call = next(k for k, v in genome.CALLS.items() if v == c)
                assert (g, str(call)) not in cn_alerted, (f.id, a.key)
            else:
                first = ev.first_detection([o for o in obs.get(g, ()) if o["change"] == c])
                assert entry in {o["entry_id"] for o in first}, (f.id, a.key)
                assert (g, c, entry) not in later and (entry, g, c) not in new, (f.id, a.key)
            checked += 1
    assert checked >= 10


def test_an_observation_another_page_alerts_is_not_alerted_here():
    """A change first seen in a later tissue sample is the sequencing page's alert."""
    f = make(rx("palbociclib", "2025-03-01"), seq("2025-02-01", ("TP53", "p.R175H", 100, 400)),
             seq("2025-09-01", ("RB1", "p.R552*", 120, 400), sample="S2"),
             biomarkers={"ER": "positive"})
    from tumorkit.workbench import sequencing
    assert any(a.key == "seq:RB1:p.R552*:new" for a in sequencing.alerts(f))
    assert ev.alerts(f) == []
    # and a change seen before the drug was given is not raised as acquired under it
    g = make(rx("palbociclib", "2025-03-01"), seq("2025-02-01", ("RB1", "p.R552*", 120, 400)),
             biomarkers={"ER": "positive"})
    assert ev.alerts(g) == []
    h = add_version(g, [seq("2025-09-01", ("RB1", "p.R552*", 200, 400), sample="S2")], "again",
                    now=NOW)  # seen again after the drug: still not acquired under it
    assert ev.alerts(h) == []
    assert next(i for i in ev.hypotheses(h)["items"] if i["id"] == "rb1-cdk46")["seen_after"] == []


def test_a_stated_copy_number_call_counts_and_a_rules_call_does_not():
    def file(call=None, copies=None):
        cn = {"gene": "PTEN", "copies": copies, "call": call}
        return make(rx("alpelisib", "2025-03-01"),
                    seq("2025-09-01", copy_number=[cn], ploidy=2.0),
                    biomarkers={"ER": "positive"})
    stated = next(i for i in ev.hypotheses(file(call=-2))["items"] if i["id"] == "pten-loss")
    assert stated["seen"] and stated["seen"][0]["change"] == "deep deletion"
    assert ev.alerts(file(call=-2)) == []  # the sequencing page alerts a PTEN deep deletion
    ruled = next(i for i in ev.hypotheses(file(copies=1.0))["items"] if i["id"] == "pten-loss")
    assert ruled["seen"] == []  # copies against ploidy is the rule's call, an inference
    one = next(i for i in ev.hypotheses(file(call=-1))["items"] if i["id"] == "pten-loss")
    assert one["seen"] == [] and one["review"] and ev.alerts(file(call=-1)) == []


def test_the_workbench_registers_with_its_contract():
    wb = register(ev.WORKBENCH)
    assert wb.key == "evolution" and wb.kinds == () and wb.page == "app.views.evolution:render"
    f = every_row()
    keys = [x.key for x in wb.findings(f)]
    assert len(keys) == len(set(keys)) and wb.summary(f)["count"] == len(table.TABLE["breast"])
    assert all(m["source"] is None or m["source"].kind == "literature" for m in wb.methods())


# --------------------------------------------------------------------------- odd input, speed

def test_a_hand_edited_file_with_odd_details_never_raises():
    base = make().to_dict()
    odd = [
        {"kind": "treatment", "name": "???", "date": "2025-01-01", "details": {"drugs": [],
                                                                              "intent": 7}},
        {"kind": "treatment", "name": "letrozole", "date": None, "details": {}},
        {"kind": "imaging", "name": "CT", "date": "2025-02-01",
         "details": {"read": {"status": None, "new_sites": [3, "", None]}}},
        {"kind": "imaging", "name": "CT", "date": "2025-02-02", "details": {"read": None}},
        {"kind": "pathology", "name": "Report", "date": None,
         "details": {"facts": [{"name": "ER", "value": "weakly positive", "sentence": ""},
                               {"name": "HER2", "value": "2+", "sentence": "", "field": ""}]}},
        {"kind": "sequencing", "name": "Seq", "date": "2025-03-01",
         "details": {"variants": [{"gene": "ESR1", "change": "p.Y537S", "vaf": None,
                                   "alt": None, "depth": 0}],
                     "purity": 0.5, "copy_number": [{"gene": "ESR1", "copies": None,
                                                     "call": 0}], "sample_type": ""}},
        {"kind": "sequencing", "name": "Plasma", "date": None,
         "details": {"variants": [], "sample_type": "plasma", "tracked": []}},
        {"kind": "evidence", "name": "CIViC", "details": {
            "source": "civic", "ref": "EID1", "statement": "synthetic", "about": {"gene": "ESR1"},
            "profile": 12}},
    ]
    base["entries"] = [{"id": f"e{i:04d}", "result": "", "end_date": None, "workbench": "",
                        "status": "implemented", "source": "hand-edited", **e}
                       for i, e in enumerate(odd, 1)]
    base["versions"].append({"n": 2, "created": NOW, "event": "hand-edited",
                             "entry_ids": [e["id"] for e in base["entries"]], "withdrawn": [],
                             "profile": {"biomarkers": ["ER positive"]}})
    f = PatientFile.from_dict(base)
    for fn in (ev.context, ev.hypotheses, ev.findings, ev.alerts, ev.dynamics, ev.summary):
        fn(f)
    assert ev.context(f)["receptors"] == {"HR": None, "HER2": None}
    assert ev.context(f)["first_metastasis"] is None  # no site named in words
    base["versions"][1]["profile"] = {"biomarkers": {"ER": 5, 3: "positive", "PR": None}}
    assert ev.context(PatientFile.from_dict(base))["receptors"]["HR"] is None


def test_five_thousand_variants_stay_quick():
    many = [(f"G{i}", f"p.A{i}T", 100 + i % 50, 500) for i in range(5000)]
    cn = [{"gene": f"G{i}", "copies": 2.0, "call": 0} for i in range(5000)]
    f = make(rx("letrozole", "2025-01-10"),
             seq("2025-06-01", *many, ("ESR1", "p.Y537S", 90, 400), purity=0.6, copy_number=cn),
             seq("2025-09-01", *many[:2000], sample="S2", purity=0.6),
             biomarkers={"ER": "positive"})
    t = time.perf_counter()
    for fn in (ev.hypotheses, ev.findings, ev.alerts, ev.dynamics):
        fn(f)
    assert time.perf_counter() - t < 60
