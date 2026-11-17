"""The evidence chain: each sentence linked to the refs behind it, with their labels."""

from tumorkit import synthetic
from tumorkit.agent import chain, tools

BREAST = next(f for f in synthetic.build() if f.id == "SYN-BREAST-001")
RESULTS = [tools.call(BREAST, name, {}) for name in ("profile", "timeline", "findings", "alerts")]


def one(sentence, results=RESULTS):
    [out] = chain.link(sentence, results)
    return out


def test_a_sentence_links_to_the_entry_and_the_finding_behind_it():
    out = one("Plasma sequencing of 2026-02-26 found ESR1 p.Y537S.")
    refs = {r["ref"]: r for r in out["refs"]}
    assert {"e0032", "seq:ESR1:p.Y537S", "seq:ESR1:p.Y537S:new"} <= set(refs)
    assert "seq:PIK3CA:p.H1047R" not in refs  # it shares the date, not the variant
    # the entry, the finding and the alert are observed; the resistance routes that name the
    # variant seen are linked too, after them and with their own label
    assert all(r["evidence"] == "observed" for r in out["refs"] if not r["ref"].startswith("evo:"))
    assert all(r["evidence"] == "hypothesis" for r in out["refs"] if r["ref"].startswith("evo:"))
    order = [r["evidence"] for r in out["refs"]]
    assert order == sorted(order, key=["observed", "model inference", "hypothesis"].index)
    assert refs["e0032"]["tool"] == "timeline"
    assert out["entries"][0] == "e0032"


def test_refs_are_listed_observed_first_whatever_order_the_results_came_in():
    results = [{"tool": "findings", "items": [
        {"ref": "evo:esr1", "evidence": "hypothesis", "entry_ids": ["e0033", "e0032"],
         "text": "ESR1 p.Y537S, seen on 2026-02-26, is described as a route of resistance"},
        {"ref": "seq:ESR1:p.Y537S", "evidence": "observed",
         "text": "ESR1 p.Y537S in plasma on 2026-02-26", "entry_ids": ["e0032"]}]}]
    out = one("Plasma sequencing of 2026-02-26 found ESR1 p.Y537S.", results)
    assert [(r["ref"], r["evidence"]) for r in out["refs"]] == [
        ("seq:ESR1:p.Y537S", "observed"), ("evo:esr1", "hypothesis")]
    assert out["entries"] == ["e0032", "e0033"]  # the observation's entry leads


def test_a_shared_date_alone_does_not_link_every_value_of_that_day():
    out = one("Alkaline phosphatase was 142 U/L on 2026-02-10.")
    refs = [r["ref"] for r in out["refs"]]
    assert {"e0027", "labs:Alkaline phosphatase:latest"} <= set(refs)
    assert out["entries"] == ["e0027"]  # not e0025, e0026, e0028 to e0030 of the same day


def test_a_profile_sentence_links_to_the_profile_field():
    out = one("The recorded stage is IIB.")
    assert [r["ref"] for r in out["refs"]] == ["profile:stage"]


def test_labels_come_from_the_items():
    results = [{"tool": "risk", "items": [
        {"ref": "risk:5y", "evidence": "model inference", "text": "RISK7 score 0.31",
         "entry_ids": ["e0010"]},
        {"ref": "lit:SYN-1", "evidence": "hypothesis", "text": "RISK7 in a cohort study"}]}]
    out = one("The RISK7 score is 0.31.", results)
    assert [(r["ref"], r["evidence"]) for r in out["refs"]] == [
        ("risk:5y", "model inference"), ("lit:SYN-1", "hypothesis")]
    assert out["entries"] == ["e0010"]


def test_a_sentence_with_nothing_to_trace_has_no_refs():
    assert one("This note is set out for clinician review.") == {
        "sentence": "This note is set out for clinician review.", "refs": [], "entries": []}
