"""Cancer-specific data the sequencing workbench reads, keyed by the cancer's name in lower case.
A file of a cancer with no row here gets none of them. Each row names its source; what a row
says is what the paper reports, for clinician review, never a recommendation.

``WATCH``: alterations a source reports emerging under a drug class (``tumorkit.drugs`` class
names). ``PATHWAY_SAYS``: what each paper behind a ``tumorkit.genesets.PATHWAYS`` grouping
reports. Both from MuFFLe++ ``workbench/genomics.LITERATURE`` and ``workbench/genome.PATHWAYS``
(MIT), the trials' wording cut to what they observed.
"""

from __future__ import annotations

# the codon is not checked against the domain: the row says what the trial looked at
LBD = "an ESR1 mutation; the trial looked at mutations in the ligand-binding domain"
WATCH = {"breast": (
    {"gene": "ESR1", "alteration": LBD,
     "under_class": "aromatase inhibitor", "under_text": "an aromatase inhibitor with palbociclib",
     "source": "Bidard et al. 2022, PADA-1, Lancet Oncol 2022;23:1367-1377",
     "url": "https://doi.org/10.1016/S1470-2045(22)00555-1",
     "level": "randomized phase 3 trial (literature, not a CIViC level)",
     "finding": "a rising ESR1 mutation in blood was found under an aromatase inhibitor with "
                "palbociclib before progression on imaging",
     "detect": "in the trial: ESR1 mutation in plasma ctDNA, tested every 2 months",
     "population": "patients with ER-positive, HER2-negative advanced breast cancer on a "
                   "first-line aromatase inhibitor with palbociclib"},
    {"gene": "ESR1", "alteration": LBD,
     "under_class": "aromatase inhibitor",
     "under_text": "an aromatase inhibitor with a CDK4/6 inhibitor",
     "source": "Bidard et al. 2025, SERENA-6, N Engl J Med",
     "url": "https://doi.org/10.1056/NEJMoa2502929",
     "level": "randomized phase 3 trial (literature, not a CIViC level)",
     "finding": "an emerging ESR1 mutation was found in blood under an aromatase inhibitor with "
                "a CDK4/6 inhibitor before progression on imaging",
     "detect": "in the trial: ESR1 mutation in plasma ctDNA, tested every 2 to 3 months",
     "population": "patients with HR-positive, HER2-negative advanced breast cancer on a "
                   "first-line aromatase inhibitor with a CDK4/6 inhibitor"},
)}

# cancer -> pathway -> ((reference key in tumorkit.genesets.REFERENCES, what it reports), ...)
PATHWAY_SAYS = {"breast": {
    "ER signaling": (
        ("tcga2012", "GATA3 is one of three genes mutated in more than 10% of breast cancers; "
                     "TBX3 newly significantly mutated; FOXA1 at or near significance"),
        ("razavi2018", "ESR1 and the estrogen receptor transcriptional regulators MYC, CTCF, "
                       "FOXA1 and TBX3 were altered more often in tumors exposed to hormonal "
                       "therapy (692 of 1,918)")),
    "HER2 / RTK": (
        ("tcga2012", "focal amplifications of regions containing HER2/ERBB2 and HER1/EGFR; FGFR "
                     "amplifications in luminal tumours, FGFR1 among the RTKs amplified in some "
                     "basal-like cancers"),
        ("razavi2018", "activating ERBB2 mutations were more than twice as common in "
                       "endocrine-resistant tumors"),
        ("nikzainal2016", "ERBB2 and the ZNF703/FGFR1 locus among the 10 most frequently altered "
                          "driver genes in 560 genomes")),
    "PI3K / AKT / mTOR": (
        ("tcga2012", "PIK3CA, PTEN, AKT1 and PIK3R1 significantly mutated; PIK3CA in 45% of "
                     "luminal A tumors"),
        ("sanchezvega2018", "the PI3K pathway altered by activating PIK3CA events and "
                            "inactivating events in PTEN or PIK3R1")),
    "Cell cycle": (
        ("tcga2012", "amplifications of cyclin D1/CDK4/CDK6 in luminal tumours; RB1 "
                     "significantly mutated"),
        ("sanchezvega2018", "cell-cycle events include CDKN2A mutation, RB1 loss and CDK6 "
                            "amplification; MDM2 and CDK4 lie close in the genome and were "
                            "almost always co-amplified")),
    "TP53 and DNA repair": (
        ("tcga2012", "TP53 mutated in more than 10% of breast cancers; the pathway also "
                     "inactivated by ATM loss and MDM2 amplification; germline variants in ATM, "
                     "BRCA1, BRCA2, CHEK2 and others"),
        ("nikzainal2016", "rearrangement signatures tied to deficient BRCA1 or BRCA2 function "
                          "(homologous-recombination repair); ATM and PALB2 among the "
                          "double-strand-break repair genes examined")),
    "MAP kinase": (
        ("tcga2012", "likely inactivating mutations in MAP3K1 and MAP2K4 in 12% of luminal A "
                     "tumors; NF1 newly significantly mutated"),
        ("razavi2018", "NF1 loss-of-function mutations more than twice as common in "
                       "endocrine-resistant tumors; KRAS among the enriched MAPK-pathway genes")),
    "Chromatin": (
        ("pereira2016", "KMT2C (MLL3) mutated in 11.4% of 2,433 primary breast tumours"),
        ("razavi2018", "ARID1A among the epigenetic regulators enriched in hormone-receptor-"
                       "positive metastatic tumors"),
        ("tcga2012", "MLL3 (KMT2C) significantly mutated, with focal deletions")),
}}
