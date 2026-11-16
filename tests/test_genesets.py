"""Every shared gene set has a source, and every name is an upper-case gene symbol."""
import re

from tumorkit import genesets

SYMBOL = re.compile(r"[A-Z][A-Z0-9-]*")


def test_every_set_names_genes_and_sources_that_exist():
    for cancer, pathways in genesets.PATHWAYS.items():
        assert cancer == cancer.lower().strip() and pathways
        for name, row in pathways.items():
            assert set(row) == {"genes", "sources"}, name
            assert row["genes"] and all(SYMBOL.fullmatch(g) for g in row["genes"]), name
            assert len(set(row["genes"])) == len(row["genes"]), name
            assert row["sources"] and set(row["sources"]) <= set(genesets.REFERENCES), name
    assert set(genesets.CH_GENES) == set(genesets.CH_SOURCES) == {"general"}
    for cancer, genes in genesets.CH_GENES.items():
        assert genes and all(SYMBOL.fullmatch(g) for g in genes)
        assert set(genesets.CH_SOURCES[cancer]) <= set(genesets.REFERENCES)
    assert genesets.CH_GENES["general"] == ("DNMT3A", "TET2", "ASXL1")
    breast = {g for p in genesets.PATHWAYS["breast"].values() for g in p["genes"]}
    assert len(breast) == 29  # as in MuFFLe++


def test_every_reference_has_a_pmid_and_a_doi():
    for key, (cite, where, pmid, doi, title) in genesets.REFERENCES.items():
        assert cite and where and title, key
        assert pmid.isdigit() and doi.startswith("10."), key
        assert genesets.reference(key)["url"] == f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    assert genesets.reference("jaiswal2014")["doi_url"] == "https://doi.org/10.1056/NEJMoa1408617"
    assert genesets.reference("nope") == {}
