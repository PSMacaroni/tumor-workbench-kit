"""The omics workbench's data: gene and antibody names keyed by the cancer's name in lower case
(or ``general``), each with its source and license. Gene names are HGNC symbols (HGNC, CC0),
given as facts with their citation; no table from a paper is copied.

What does not ship, and why (docs/registry.md, lead decisions D3 and D4): PAM50 centroids
(genefu, Artistic-2.0: fetch, do not copy), the RPPA pathway members of Akbani et al. 2014
(article CC BY-NC-SA 3.0), the ESTIMATE gene lists (no Creative Commons license) and MSigDB
Hallmark sets (the registry row is not yet verified on MSigDB's own page, which makes it a lead,
not a permission). A project passes such sets and centroids as data (``omics.SETS``,
``omics.CENTROIDS`` or the functions' arguments).
"""

from __future__ import annotations

# key -> citation. The MuFFLe++ rows come from its workbench/omics.py (REFERENCES and
# METHYLATION_GENES, each checked in PubMed there, kept in the form it wrote them); foroutan2018
# and du2010 were added here and are not re-checked against PubMed yet.
REFERENCES = {
    "rooney2015": "Rooney MS et al. Molecular and genetic properties of tumors associated with "
                  "local immune cytolytic activity. Cell 2015;160:48-61. "
                  "doi:10.1016/j.cell.2014.12.033",
    "lee2008": "Lee E et al. Inferring pathway activity toward precise disease classification. "
               "PLoS Comput Biol 2008;4:e1000217. doi:10.1371/journal.pcbi.1000217",
    "foroutan2018": "Foroutan M et al. Single sample scoring of molecular phenotypes. BMC "
                    "Bioinformatics 2018;19:404. doi:10.1186/s12859-018-2435-4",
    "parker2009": "Parker JS et al. Supervised risk predictor of breast cancer based on intrinsic "
                  "subtypes. J Clin Oncol 2009;27:1160-7. doi:10.1200/JCO.2008.18.1370",
    "du2010": "Du P et al. Comparison of Beta-value and M-value methods for quantifying "
              "methylation levels by microarray analysis. BMC Bioinformatics 2010;11:587. "
              "doi:10.1186/1471-2105-11-587",
    "hgnc": "HGNC, the HUGO Gene Nomenclature Committee (genenames.org), CC0",
    "ottaviano1994": "Ottaviano et al. 1994, Cancer Res 54:2552, PMID 8168078",
    "esteller2000": "Esteller et al. 2000, J Natl Cancer Inst 92:564, doi:10.1093/jnci/92.7.564",
    "dammann2005": "Dammann et al. 2005, Histol Histopathol 20:645, doi:10.14670/HH-20.645",
    "esteller1998": "Esteller et al. 1998, Cancer Res 58:4515, PMID 9788592",
    "herman1995": "Herman et al. 1995, Cancer Res 55:4525, PMID 7553621",
}
FACTS = "gene names as facts with their citation; no table copied"

# Rooney et al. 2015: cytolytic activity is the geometric mean of GZMA and PRF1 expression in
# TPM (0.01 offset). Measured across TCGA's solid tumors, so not cancer-specific.
CYTOLYTIC = {"genes": ("GZMA", "PRF1"), "offset": 0.01, "source": "rooney2015", "license": FACTS}

# Gene sets a project ships: cancer -> name -> {"genes": (...), "source": text, "license": text}.
# None ship with the kit (see the module docstring).
SETS: dict[str, dict] = {}

# A recorded biomarker beside its gene's own measurement: the gene whose RNA reads it (HGNC) and
# the antibody targets of a protein array that read it, compared after upper-casing and dropping
# every character that is not a letter or a digit (GDC writes ER-alpha, MuFFLe++'s Xena file
# ERALPHA). The antibody names are curated here from the targets' names, not from a paper.
MARKERS = {"breast": {
    "ER": {"rna": "ESR1", "protein": ("ERALPHA",), "source": "hgnc"},
    "PR": {"rna": "PGR", "protein": ("PR",), "source": "hgnc"},
    "HER2": {"rna": "ERBB2", "protein": ("HER2",), "source": "hgnc"},
}}

# Promoter methylation read for these genes, with why each is read (MuFFLe++ METHYLATION_GENES;
# PGR is left out: MuFFLe++ checked no promoter-silencing study for it). ``transcript`` names a
# gene with two studied promoters: a gene-level value cannot tell which one it read.
METHYLATION = {"breast": {
    "ESR1": {"why": "methylation of the ESR1 CpG island marks loss of ER expression",
             "source": "ottaviano1994"},
    "BRCA1": {"why": "BRCA1 promoter hypermethylation silences BRCA1 in sporadic breast tumors",
              "source": "esteller2000"},
    "RASSF1": {"why": "RASSF1A promoter hypermethylation is frequent in breast and other "
                      "carcinomas", "source": "dammann2005",
               "transcript": "RASSF1A (the gene also makes RASSF1C from another promoter)"},
    "GSTP1": {"why": "GSTP1 promoter hypermethylation in about 30% of breast carcinomas, with "
                     "loss of the protein", "source": "esteller1998"},
    "CDKN2A": {"why": "de novo methylation of the CDKN2A (p16) CpG island in primary breast "
                      "tumors", "source": "herman1995",
               "transcript": "p16INK4a (the gene also makes p14ARF from another promoter)"},
}}


def cite(key: str) -> str:
    """The citation of a reference key, or the key itself when it is a citation already."""
    return REFERENCES.get(key, key)
