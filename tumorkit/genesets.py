"""Gene sets more than one workbench reads, keyed by the cancer's name in lower case or
``general``, each with the papers it comes from (``REFERENCES``). Gene names are upper-case HGNC
symbols, given as facts with their citation. A set says which genes a source groups together;
a hit on one is not proof the pathway is active in a tumor (a hypothesis, for clinician review).
"""

from __future__ import annotations

# key -> (citation, journal, PMID, DOI, title). The five breast rows are from MuFFLe++
# workbench/genome.REFERENCES (each checked against PubMed there on 2026-10-20); jaiswal2014 and
# razavi2019 match MuFFLe++ workbench/ctdna.py, their PMIDs checked by DOI on 2026-11-16.
REFERENCES = {
    "tcga2012": ("Cancer Genome Atlas Network 2012", "Nature 2012;490:61-70", "23000897",
                 "10.1038/nature11412",
                 "Comprehensive molecular portraits of human breast tumours"),
    "sanchezvega2018": ("Sanchez-Vega et al. 2018", "Cell 2018;173:321-337.e10", "29625050",
                        "10.1016/j.cell.2018.03.035",
                        "Oncogenic Signaling Pathways in The Cancer Genome Atlas"),
    "razavi2018": ("Razavi et al. 2018", "Cancer Cell 2018;34:427-438.e6", "30205045",
                   "10.1016/j.ccell.2018.08.008",
                   "The Genomic Landscape of Endocrine-Resistant Advanced Breast Cancers"),
    "nikzainal2016": ("Nik-Zainal et al. 2016", "Nature 2016;534:47-54", "27135926",
                      "10.1038/nature17676",
                      "Landscape of somatic mutations in 560 breast cancer whole-genome sequences"),
    "pereira2016": ("Pereira et al. 2016", "Nat Commun 2016;7:11479", "27161491",
                    "10.1038/ncomms11479", "The somatic mutation profiles of 2,433 breast cancers "
                    "refines their genomic and transcriptomic landscapes"),
    "jaiswal2014": ("Jaiswal et al. 2014", "N Engl J Med 2014;371:2488-2498", "25426837",
                    "10.1056/NEJMoa1408617",
                    "Age-related clonal hematopoiesis associated with adverse outcomes"),
    "razavi2019": ("Razavi et al. 2019", "Nat Med 2019;25:1928-1937", "31768066",
                   "10.1038/s41591-019-0652-7", "High-intensity sequencing reveals the sources "
                   "of plasma circulating cell-free DNA variants"),
}

# cancer -> pathway -> its genes and the references that group them; from MuFFLe++
# workbench/genome.PATHWAYS (what each paper reports is the sequencing workbench's to show).
# No "general" key: MuFFLe++ has no pan-cancer grouping, and one would need its own source.
PATHWAYS = {"breast": {
    "ER signaling": {"genes": ("ESR1", "GATA3", "FOXA1", "TBX3", "MYC"),
                     "sources": ("tcga2012", "razavi2018")},
    "HER2 / RTK": {"genes": ("ERBB2", "EGFR", "FGFR1"),
                   "sources": ("tcga2012", "razavi2018", "nikzainal2016")},
    "PI3K / AKT / mTOR": {"genes": ("PIK3CA", "PTEN", "AKT1", "PIK3R1"),
                          "sources": ("tcga2012", "sanchezvega2018")},
    "Cell cycle": {"genes": ("CCND1", "CDK4", "CDK6", "RB1", "CDKN2A"),
                   "sources": ("tcga2012", "sanchezvega2018")},
    "TP53 and DNA repair": {"genes": ("TP53", "MDM2", "ATM", "BRCA1", "BRCA2", "PALB2"),
                            "sources": ("tcga2012", "nikzainal2016")},
    "MAP kinase": {"genes": ("NF1", "KRAS", "MAP3K1", "MAP2K4"),
                   "sources": ("tcga2012", "razavi2018")},
    "Chromatin": {"genes": ("ARID1A", "KMT2C"),
                  "sources": ("pereira2016", "razavi2018", "tcga2012")},
}}

# genes where clonal hematopoiesis variants are most often found: a plasma variant in one may
# come from blood cells, not the tumor. Jaiswal 2014: most such variants were in these three;
# Razavi 2019: not exhaustive, matched white-cell sequencing is needed to call a variant
# tumor-derived. Not cancer-specific.
CH_GENES = {"general": ("DNMT3A", "TET2", "ASXL1")}
CH_SOURCES = {"general": ("jaiswal2014", "razavi2019")}


def reference(key: str) -> dict:
    """One reference as a dict with its PubMed and DOI links; {} for an unknown key."""
    if key not in REFERENCES:
        return {}
    cite, where, pmid, doi, title = REFERENCES[key]
    return {"key": key, "cite": cite, "where": where, "pmid": pmid, "doi": doi, "title": title,
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", "doi_url": f"https://doi.org/{doi}"}
