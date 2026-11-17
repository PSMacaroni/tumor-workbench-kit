"""The ctDNA workbench's thresholds, trial triggers and markers, each with where it comes from.

Data is keyed by the cancer's name in lower case; a cancer with no row has no triggers and no
marker. The rising, falling, cleared and flat thresholds are placeholders (MuFFLe++ docs/ctdna.md
gives no source for them): they must never look validated. Molecular response cut-offs come from
the literature, which states there is no consensus definition.
"""

from __future__ import annotations

from tumorkit.model import LITERATURE, PLACEHOLDER, Source

DEFAULT_LIMIT = 0.001  # a fraction: 0.1% allele fraction
LIMIT_SOURCE = Source(PLACEHOLDER, "0.1% allele fraction, used when the assay states no "
                                   "detection limit; not an assay's validated limit")
RISE_FACTOR, FALL_FACTOR = 2.0, 0.5
RISE_SOURCE = Source(PLACEHOLDER, "at least twice the previous detected allele fraction "
                                  "(MuFFLe++'s rule, no published source)")
FALL_SOURCE = Source(PLACEHOLDER, "at most half the previous detected allele fraction "
                                  "(MuFFLe++'s rule, no published source)")
CLEAR_SAMPLES = 2
CLEAR_SOURCE = Source(PLACEHOLDER, "below the detection limit at 2 consecutive covered draws "
                                   "after detection (MuFFLe++'s rule, no published source)")
STABLE_RATIO, STABLE_MIN = 1.5, 3
STABLE_SOURCE = Source(PLACEHOLDER, "highest over lowest detected allele fraction under 1.5 "
                                    "across 3 or more draws (MuFFLe++'s rule, no published source)")

# molecular response (ctDNA), not the RECIST response of the response workbench
CTMONITR = ("Friends of Cancer Research ctMoniTR project, "
            "https://friendsofcancerresearch.org/wp-content/uploads/The-ctMoniTR-Project_.pdf; "
            "Vega DM et al., JCO Precis Oncol 2022;6:e2100372, doi 10.1200/PO.21.00372 "
            "(PMID 35952319): percent change in maximum allele fraction from baseline to an "
            "on-treatment draw, pooled from five trials in advanced non-small-cell lung cancer on "
            "immune checkpoint inhibitors")
NO_CONSENSUS = ("there is no consensus definition of molecular response: the cut-offs are shown "
                "side by side, none is validated for this cancer by the kit")
MR_BANDS = (("MR50", 0.5), ("MR90", 0.9), ("MR100", 1.0))  # fall of at least this share
MR_SOURCE = Source(LITERATURE, f"{CTMONITR}; {NO_CONSENSUS}")

RAZAVI_2019 = ("Razavi et al., Nat Med 2019, doi 10.1038/s41591-019-0652-7: most cell-free DNA "
               "variants in patients with cancer had features of clonal hematopoiesis; matched "
               "white-cell sequencing is needed to call a variant tumor-derived")
JAISWAL_2014 = ("Jaiswal et al., N Engl J Med 2014, doi 10.1056/NEJMoa1408617: most clonal "
                "hematopoiesis variants were in DNMT3A, TET2 and ASXL1")
CH_SOURCE = Source(LITERATURE, f"{JAISWAL_2014}; {RAZAVI_2019}")

PADA_1 = ("Bidard et al., Lancet Oncol 2022 (PADA-1), doi 10.1016/S1470-2045(22)00555-1: "
          "studied patients on a first-line aromatase inhibitor with palbociclib whose ctDNA "
          "showed a newly present or increased ESR1 mutation without synchronous progression; "
          "median progression-free survival 11.9 vs 5.7 months between its two arms")
SERENA_6 = ("Bidard et al., N Engl J Med 2025 (SERENA-6), doi 10.1056/NEJMoa2502929: studied an "
            "ESR1 mutation emerging in ctDNA tested every 2 to 3 months during a first-line "
            "aromatase inhibitor with a CDK4/6 inhibitor; median progression-free survival 16.0 "
            "vs 9.2 months between its two arms")
SCHIAVON_2015 = ("Schiavon et al., Sci Transl Med 2015, doi 10.1126/scitranslmed.aac7551: ESR1 "
                 "mutations were rarely acquired during adjuvant aromatase inhibitor therapy "
                 "(3 of 52) and commonly during aromatase inhibitor therapy for metastatic "
                 "disease (16 of 44)")

# what a published trial studied, by cancer: a hypothesis for clinician review, never an
# instruction. ``studied`` rows are (aspect, what the trial studied, which record fact to set
# beside it): on (treatments given that day), intent (their stated intent), progression (imaging
# or an event at or before the draw), next (the next treatment recorded).
TRIGGERS = {"breast": (
    {"gene": "ESR1", "calls": ("new", "rising"), "under_class": "aromatase inhibitor",
     "what": "a new or rising ESR1 mutation in plasma while on an aromatase inhibitor",
     "studied": (
         ("Treatment", "first-line therapy for advanced disease: an aromatase inhibitor with "
                       "palbociclib (PADA-1) or a CDK4/6 inhibitor (SERENA-6)", "on"),
         ("Setting", "metastatic; ESR1 is acquired mostly under an aromatase inhibitor for "
                     "metastatic disease, rarely in the adjuvant setting (Schiavon 2015)",
          "intent"),
         ("Progression", "no synchronous progression (PADA-1 enrolled only those)",
          "progression"),
         ("Monitoring", "serial ctDNA, every 2 to 3 months in SERENA-6", "monitoring"),
         ("What the record shows next", "", "next")),
     "sources": (PADA_1, SERENA_6, SCHIAVON_2015)},
)}

# the tumor marker set beside ctDNA calls, by cancer (an analyte name as the labs route stores it)
MARKERS = {"breast": ("CA 15-3",)}

CANNOT_SEE = (
    "where the disease is: ctDNA has no location; imaging does",
    "a tumor that sheds little DNA: a value near or below the detection limit can be a false "
    "negative, so \"not detected\" is not \"absent\"",
    "a blood-cell variant from a tumor variant, without matched white-cell sequencing (clonal "
    "hematopoiesis; Razavi 2019)",
    "anything the assay did not look for: other genes, copy number, fusions, expression",
    "tumor size: an allele fraction moves with shedding and with the cell-free DNA of other "
    "cells, not only with burden",
    "what to give: trial evidence shown here is for clinician review, never a recommendation",
)
