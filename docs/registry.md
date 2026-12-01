# Registry of sources

The kit's rule: check a source's license and access terms **before** using it, and record the
check here. This page lists the knowledge sources, public data sets, code systems, clinical
criteria and models a cancer-data app is likely to want. A project built on the kit starts from
this list and keeps it current. Nothing here is legal advice.

This registry has 173 rows: 48 were read on a primary page on 2026-11-16, 44 rest on a check in
October 2026 that was not repeated, and 81 are not verified on a primary page.

## How to read a row

**Verdict**, one per row, sometimes followed by a short condition:

- **ship**: may be included in an MIT repository, with the attribution the terms ask for.
- **fetch**: fetch at run time from its owner; the repository holds its name, address and
  version, and no copy of the source itself. A row's condition may allow a small derived or dated
  piece (a snapshot, a few values, a model trained on it) where the license permits, attributed.
- **local only**: may be used on a private machine; nothing it produces (data, model outputs,
  numbers about one patient) is published, hosted or sent to a language model.
- **avoid**: its terms forbid the use, or they could not be established.

**Checked** says when and how the terms were read:

- `2026-11-16, primary page`: read on the source's own page that day.
- `2026-11-16, not verified on a primary page`: taken from a search result, a third-party page or
  memory. Read the source's own terms before code depends on the row.
- `2026-10, earlier check, not re-read`: checked in October 2026 and not repeated. Read it again
  before relying on it.
- `notes disagree`: two readings of the terms differ; the row gives both, and the verdict follows
  the stricter license or verdict that was found.

**Access** is open (no account), registration (an account or a click-through), application (a
reviewed request), key (an API key or token), subscription (paid), journal article (the
published paper; whether it is free depends on the journal) or not known.

**Serves** names the parts of the kit in `docs/roadmap.md` that would use the source.

## Knowledge sources and APIs

### Variant and gene evidence

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| CIViC | curated clinical evidence for variants in any cancer, each item cited | content [CC0 1.0][cc0]; code MIT ([FAQ](https://civic.readthedocs.io/en/latest/about/faq.html)) | open: GraphQL API, nightly and monthly release files | **ship** a dated snapshot, each item with its citation; live calls also fine | evidence, sequencing, case agent | 2026-11-16, primary page |
| ClinGen | gene-disease validity, dosage sensitivity, actionability, expert variant curations | curated content [CC0 1.0][cc0]; attribution with the access date asked; logo needs approval; not for diagnosis without a genetics professional ([terms](https://clinicalgenome.org/docs/terms-of-use/)) | open: downloads and APIs | **ship** a snapshot, attributed and dated | evidence, sequencing | 2026-11-16, primary page |
| ClinVar | germline (and some somatic) variant classifications with review status | NCBI public database; no license statement found; attribution asked; redistribution terms not established ([NCBI](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)) | open: FTP, E-utilities, also inside Ensembl VEP results | **fetch**; show derived classification lines only | sequencing, evidence | 2026-11-16, not verified on a primary page |
| Cancer Hotspots (MSK) | recurrent somatic mutation hotspots | no license found ([site](https://www.cancerhotspots.org/)) | open: web and API | **avoid** until its terms are read | sequencing | 2026-11-16, not verified on a primary page |
| MyVariant.info | one call that returns many annotation sources for a variant | service terms not found (the terms page was missing); each embedded source keeps its own license ([docs](https://docs.myvariant.info/)) | open: REST API | **avoid** until its terms are read; then keep only fields from open sources | sequencing | 2026-11-16, not verified on a primary page |
| Ensembl VEP REST | variant consequences on MANE transcripts, with co-located ClinVar and AlphaMissense values | [EMBL-EBI terms of use](https://www.ebi.ac.uk/about/terms-of-use); code [Apache-2.0][apache]; drop the COSMIC and HGMD ids it returns | open: REST (rate limit not confirmed) | **fetch** | sequencing, intake, evidence | 2026-10, earlier check, not re-read |
| gnomAD | population allele frequencies, to set common germline variants aside | data [CC0 1.0][cc0] per third-party pages, with a pledge not to re-identify; v4 includes UK Biobank exomes under an agreement ([policies](https://gnomad.broadinstitute.org/policies)) | open: GraphQL API, cloud bulk files | **fetch** | sequencing, ctDNA | 2026-11-16, not verified on a primary page |
| AlphaMissense | predicted pathogenicity of missense variants (a model inference, not validated for clinical use) | [CC BY 4.0][cc-by-4] per the README and the [Zenodo record](https://doi.org/10.5281/zenodo.10813168); the 2023 file's own header still says CC BY-NC-SA 4.0 | open: Zenodo tables, also inside VEP results | **fetch**; scores of a few variants may ship, attributed | sequencing | 2026-10, earlier check, not re-read |

### Drugs, labels and trials

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| ClinicalTrials.gov API v2 | trials by condition, intervention, gene term, status, location | site terms: free to use; credit it, show the date the data were processed, say what was changed; some records carry third-party copyright ([terms](https://clinicaltrials.gov/about-site/terms-conditions)) | open: REST, no key; no official rate limit found | **fetch**, with a dated snapshot for when it is down | evidence, case agent | 2026-10, earlier check, not re-read |
| openFDA | drug labels, adverse-event reports, enforcement reports, NDC directory | [CC0 1.0][cc0] in general; some data flagged as not public domain; no warranty ([terms](https://open.fda.gov/terms/)) | key optional: 1,000 calls a day per IP without one, 120,000 with a free key | **fetch**; a dated snapshot may ship | evidence, timeline, case agent | 2026-11-16, primary page |
| DailyMed (NLM) | current structured product labels and their history | FDA label text is a U.S. government record; the service links to NLM's copyright page, which was not read ([services](https://dailymed.nlm.nih.gov/dailymed/app-support-web-services.cfm)) | open: REST v2, bulk zips | **fetch** | evidence, timeline | 2026-11-16, not verified on a primary page |
| FDA oncology approval notifications | dated list of oncology approvals with a short summary each | U.S. federal web page; no license statement read ([page](https://www.fda.gov/drugs/resources-information-approved-drugs/oncology-cancer-hematologic-malignancies-approval-notifications)) | open: HTML only, no API | **fetch**, or keep a dated list of links by hand | evidence, timeline | 2026-11-16, not verified on a primary page |
| ChEMBL 36 | drug mechanisms, targets, highest trial phase, indications | [CC BY-SA 3.0][cc-by-sa-3]: attribution, share-alike | open: REST, release dumps | **fetch**; a shipped snapshot must be a separate CC BY-SA file | evidence | 2026-11-16, not verified on a primary page |
| Open Targets Platform | target-disease associations, known drugs with phase, tractability | data [CC0 1.0][cc0]; code Apache-2.0 ([licence](https://platform-docs.opentargets.org/licence)) | open: GraphQL, release files | **ship** a dated snapshot; live calls also fine | evidence, omics | 2026-11-16, primary page |
| DGIdb 5.0 | drug-gene interactions gathered from about 40 sources | DGIdb's own terms not found; each source keeps its license, some non-commercial, some share-alike ([site](https://dgidb.org/)) | open: GraphQL | **avoid** until its terms are read; then keep only open sources | evidence | 2026-11-16, not verified on a primary page |
| ClinPGx (formerly PharmGKB) | pharmacogenomic annotations, including guideline and label annotations | [CC BY-SA 4.0][cc-by-sa-4] per third-party pages; heavy users are asked to tell the team ([site](https://www.clinpgx.org/)) | open: REST | **fetch**; share-alike if shipped | evidence, labs | 2026-11-16, not verified on a primary page |

### Literature, pathways and gene lists

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| NCI PDQ summaries | clinician-level treatment and screening summaries per cancer | NCI text is free to reuse with credit; the PDQ name only on unchanged copies; NCI asks for links rather than copies ([reuse](https://www.cancer.gov/policies/copyright-reuse)) | open: web pages | **fetch** as a link; never show changed text under the PDQ name | evidence | 2026-11-16, primary page |
| PubMed E-utilities | citations, abstracts and PMIDs | [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/); abstracts may be under publisher copyright: cite, do not copy | open; key optional (3 calls a second without, 10 with) | **fetch** PMIDs and titles | evidence, case agent | 2026-11-16, not verified on a primary page |
| PMC Open Access subset | full-text articles that may be mined | per-article licenses in three groups: commercial use allowed (CC0, CC BY, CC BY-SA, CC BY-ND), non-commercial, other ([list](https://pmc.ncbi.nlm.nih.gov/tools/openftlist/)) | open: PMC Cloud Service, OAI-PMH, BioC API, E-utilities; the FTP service was retired in August 2026 | **fetch**; quote or show only the commercial-use group | evidence, case agent | 2026-11-16, not verified on a primary page |
| Europe PMC | search over PubMed, PMC and preprints; open full text; text-mined annotations | free, no key; the Europe PMC team, in replies on its web-services Google group, says commercial use of the web services is allowed; article text keeps its own license ([site](https://europepmc.org/)) | open: REST, 10 calls a second per IP | **fetch** | evidence, case agent | 2026-11-16, not verified on a primary page |
| OpenAlex | scholarly works and their citation graph | data [CC0 1.0][cc0]; API key and daily-budget rules changed in 2025 ([help](https://help.openalex.org/)) | key (rules not confirmed) | **fetch** | evidence | 2026-11-16, not verified on a primary page |
| Reactome | pathways, reactions, gene-to-pathway map | data [CC0 1.0][cc0]; illustrations CC BY 4.0; software mostly Apache-2.0; the FoamTree viewer has its own license ([license](https://reactome.org/pages/about/license-agreement/)) | open: REST, GMT files | **ship** the gene-pathway map | omics, evolution | 2026-11-16, primary page |
| WikiPathways | community-curated pathways | [CC0 1.0][cc0] since 2017, per the project's announcement ([site](https://www.wikipathways.org/)) | open: REST, GMT files | **ship** once its terms are read on its own page | omics | 2026-11-16, not verified on a primary page |
| MSigDB, all sets except KEGG | gene sets such as Hallmark | [CC BY 4.0][cc-by-4] for v6.0 to v7.5.1 and v2022.1 onward ([terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)) | open: download | **ship** set names and members, attributed, once its terms are read on its own page | omics | 2026-11-16, not verified on a primary page |
| MSigDB KEGG_MEDICUS sets | KEGG-derived gene sets | [CC BY-SA 4.0][cc-by-sa-4] ([terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)) | open: download | **fetch**; never mixed into MIT files | omics | 2026-11-16, not verified on a primary page |
| MSigDB KEGG_LEGACY sets | older KEGG gene sets | licensed to the Broad Institute under KEGG's own terms, which were not read ([terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)) | open: download | **avoid** | omics | 2026-11-16, not verified on a primary page |
| ESTIMATE gene lists | stromal and immune signature genes, 141 each (Yoshihara et al., Nat Commun 2013) | the article carries no Creative Commons license; gene names used as facts with the citation ([article](https://doi.org/10.1038/ncomms3612)); the ESTIMATE R package is GPL-2 and not used | open | **avoid** until it is decided whether gene names with a citation may ship: the kit ships no list, and its code takes gene sets as data a project supplies | omics | 2026-10, earlier check, not re-read |
| PAM50 centroids (genefu) | breast cancer subtype centroids, 50 genes by 5 subtypes; breast files only | genefu [Artistic-2.0][artistic]; cite Parker et al. 2009 ([article](https://doi.org/10.1200/JCO.2008.18.1370)) and genefu | open: GitHub, Bioconductor | **fetch** the table from genefu; do not copy it | omics | 2026-10, earlier check, not re-read |
| RPPA pathway members (Akbani et al. 2014) | antibody members and signs of ten protein pathway scores | the article is [CC BY-NC-SA 3.0][cc-by-nc-sa-3]; the member names are cited as facts, the table is not copied ([article](https://doi.org/10.1038/ncomms4887)) | open | **avoid** until it is decided whether member names with a citation may ship under a non-commercial, share-alike article: the kit ships none, and its code takes antibody sets as data a project supplies | omics | 2026-10, earlier check, not re-read |
| DepMap | gene dependency and drug sensitivity in cancer cell lines (hypotheses only, never patient findings) | DepMap's own data [CC BY 4.0][cc-by-4]; other projects' files on the portal keep their own licenses ([forum](https://forum.depmap.org/t/license-for-data-found-in-the-depmap-portal/130)) | open: portal downloads | **fetch**; a small attributed snapshot may ship | evolution, evidence | 2026-11-16, not verified on a primary page |
| Mayo Clinic Laboratories reference intervals | adult reference intervals per test | © Mayo Foundation, no license; numbers cited with the test ID and catalog page, no text copied ([catalog](https://www.mayocliniclabs.com/)) | open: web pages | **ship** the cited numbers only | labs, intake | 2026-10, earlier check, not re-read |

### Restricted sources

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| COSMIC | catalog of somatic mutations in cancer | free for non-commercial users after registration; commercial use through a QIAGEN license; redistribution terms not found ([downloads](https://cancer.sanger.ac.uk/cosmic/download)) | registration | **avoid**; drop COSMIC ids that other services return | sequencing | 2026-11-16, not verified on a primary page |
| OncoKB | actionability levels for variants | licensed tiers by token, academic use only; commercial use restricted ([terms](https://www.oncokb.org/terms), not read) | key | **avoid** | evidence | 2026-11-16, not verified on a primary page |
| DrugBank | drug database | a custom non-commercial license, account required, as described by a third party ([site](https://go.drugbank.com/)) | registration | **avoid**; use ChEMBL, Open Targets and openFDA | evidence | 2026-11-16, not verified on a primary page |
| NCCN Guidelines | treatment guidelines | copyrighted, not reproducible; the end-user license bars using the content as input to, or to train or test, any AI model ([EULA](https://www.nccn.org/store/EULA)) | registration | **avoid**: cite and link only; never give its text to a language model | evidence, case agent | 2026-11-16, not verified on a primary page |
| ESMO guidelines | treatment guidelines | publisher copyright; terms not read ([ESMO](https://www.esmo.org/guidelines)) | open: web pages | **avoid**: cite by DOI and link only | evidence, case agent | 2026-11-16, not verified on a primary page |

## Patient-level public data

### Clinical and genomic cohorts

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| TCGA open tier (GDC, UCSC Xena) | about 11,000 patients in 33 cancers: omics, clinical data, masked somatic mutations, diagnostic slides, pathology report PDFs | NIH GDC open-access data; cite the TCGA Research Network ([GDC](https://gdc.cancer.gov/)) | open (no dbGaP application) | **fetch**; derived values of a few cases may ship, attributed | intake, sequencing, omics, slides, documents, cohort | 2026-10, earlier check, not re-read |
| TCGA PanCanAtlas ABSOLUTE purity and ploidy | purity and ploidy per tumor | GDC open-access publication file; cite Carter et al. 2012 and Taylor et al. 2018 ([GDC](https://gdc.cancer.gov/about-data/publications/pancanatlas)) | open | **fetch**; values of bundled cases may ship | sequencing, evolution | 2026-10, earlier check, not re-read |
| cBioPortal public studies | hundreds of studies: mutations, copy number, clinical data, timelines | data [ODbL][odbl] "unless otherwise noted"; some studies restrict commercial use or redistribution; code AGPL-3.0 ([FAQ](https://docs.cbioportal.org/user-guide/faq/)) | open: REST API, datahub | **fetch**; read each study's own terms first | intake, cohort, sequencing, survival | 2026-11-16, not verified on a primary page |
| METABRIC (brca_metabric) | about 2,500 breast cancer patients: clinical data, expression, survival | no license statement found ([study](https://www.cbioportal.org/study/summary?id=brca_metabric)) | open on cBioPortal | **avoid** until its terms are read | survival, cohort | 2026-11-16, not verified on a primary page |
| MSK-CHORD (msk_chord_2024) | clinical timelines with tumor sequencing | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] ([datahub](https://github.com/cBioPortal/datahub)) | open download | **local only**: never an individual patient, a trained model or its outputs in public, hosted or in a language-model call | cohort, models | 2026-10, earlier check, not re-read |
| AACR Project GENIE 18.0-public | clinical-grade panel sequencing, about 200,000 samples | GENIE terms: no redistribution without written permission from its Coordinating Center; no re-identification; cite the release ([AACR](https://www.aacr.org/professionals/research/aacr-project-genie/)) | registration (Synapse or cBioPortal account and terms) | **local only** | cohort, sequencing | 2026-11-16, not verified on a primary page |
| CPTAC and the Proteomic Data Commons | proteomics, phosphoproteomics, matched genomics | open access with CPTAC's acknowledgement sentence; no named license found; the portal's data use agreement asks users to follow the Amsterdam Principles ([CPTAC](https://proteomics.cancer.gov/)) | open | **fetch** | omics | 2026-11-16, not verified on a primary page |
| HTAN Level 3 and 4 | processed single-cell, spatial and imaging atlases | open after free Synapse registration; no license found for Level 3 and 4 (an NCI slide lists open imaging as CC BY 4.0); Level 1 and 2 sequencing is controlled, dbGaP phs002371 ([HTAN](https://humantumoratlas.org/)) | registration | **avoid** until the license is read | omics, slides | 2026-11-16, not verified on a primary page |

### Scans

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| I-SPY2 Breast MRI (TCIA) | serial breast DCE-MRI through neoadjuvant therapy, up to four scans, with pathologic complete response; 719 patients, 1.75 TB | [CC BY 4.0][cc-by-4] plus the TCIA data usage policy and citation ([collection](https://www.cancerimagingarchive.net/collection/ispy2/)) | open (NBIA, IDC) | **fetch**; downsampled derivatives of a few patients may ship, attributed | scans, timeline, response | 2026-11-16, primary page |
| ACRIN 6698 (TCIA) | serial diffusion MRI at the same time points, with pathologic complete response; 266 patients | license not read; the [I-SPY2 page](https://www.cancerimagingarchive.net/collection/ispy2/) treats it as part of the same cohort | open | **avoid** until its own page is read | scans | 2026-11-16, not verified on a primary page |
| CMB-BRCA (TCIA) | multimodal and longitudinal: MR, CT, mammography, ultrasound, PET and whole-slide images; 101 subjects; clinical data in dbGaP (controlled) with a subset open in CTDC | [CC BY 4.0][cc-by-4] (version 6 radiology and pathology); TCIA citation required ([collection](https://www.cancerimagingarchive.net/collection/cmb-brca/)) | open (TCIA, IDC); full clinical data by application | **fetch**; derivatives may ship, attributed | scans, slides, timeline | 2026-11-16, primary page |
| Other Cancer Moonshot Biobank collections (CMB-LCA, CMB-CRC, CMB-PCA, CMB-MEL, CMB-MML, CMB-GEC) | the same design for other cancers | license per collection, not read ([TCIA](https://www.cancerimagingarchive.net/)) | open | **avoid** until each collection's page is read | scans, slides, timeline | 2026-11-16, not verified on a primary page |
| NCI Imaging Data Commons (IDC) | TCIA collections and analysis results in the cloud (DICOMweb, BigQuery) | license per series in the metadata, about 97% CC BY; NCI data use agreements per data set ([licensing](https://learn.canceridc.dev/data/licensing)) | open (idc-index, s5cmd) | **fetch**; attribute each series through its citation | scans, slides | 2026-11-16, primary page |
| TCGA-BRCA radiology (TCIA) | breast MRI and mammography of 139 TCGA-BRCA patients | [CC BY 3.0][cc-by-3]: attribution, redistribution allowed ([DOI](https://doi.org/10.7937/K9/TCIA.2016.AB2NAZRP)) | open (NBIA) | **fetch**; downsampled derivatives may ship, attributed | scans | 2026-10, earlier check, not re-read |
| NLST (via IDC) | up to three annual low-dose chest CTs; 26,254 patients; slides for 451 | [CC BY 4.0][cc-by-4] ([DOI](https://doi.org/10.7937/TCIA.HMQ8-J677)) | open (IDC) | **fetch** | scans, response, timeline | 2026-11-16, not verified on a primary page |
| NLSTSeg (IDC analysis result) | expert lesion segmentations and radiomics on NLST; 601 or 581 subjects (sources differ) | [CC BY 4.0][cc-by-4] per a third-party card only ([IDC](https://portal.imaging.datacommons.cancer.gov/analysis_results/NLSTSeg)) | open | **fetch** | scans, response | 2026-11-16, not verified on a primary page |
| LUNA25 | 4,069 chest CTs of 2,120 patients, 555 malignant and 5,608 benign nodules (from NLST) | [CC BY 4.0][cc-by-4] ([Zenodo](https://zenodo.org/records/14223624)) | open | **fetch** | scans | 2026-11-16, primary page |
| autoPET FDG-PET/CT | single-time-point PET/CT with lesion masks (lymphoma, melanoma, lung cancer), defaced | [CC BY 4.0][cc-by-4] | open | **fetch** | scans | 2026-10, earlier check, not re-read |
| Longitudinal melanoma whole-body CT (autoPET IV task 2) | baseline and follow-up CT of 300 patients, 7,182 lesion masks | license not read; the [challenge page](https://autopet-iv.grand-challenge.org/) did not load | not known | **avoid** until the license is read | scans, response | 2026-11-16, not verified on a primary page |
| HNTS-MRG 2024 | pre- and mid-radiotherapy T2 MRI of 150 head-and-neck patients, tumor and node masks | [CC BY-NC 4.0][cc-by-nc-4] ([Zenodo](https://zenodo.org/records/11199559)) | open | **local only** | scans, response | 2026-11-16, primary page |
| MU-Glioma-Post | post-treatment glioma follow-up MRI | data license not found; the article is [CC BY-NC-ND 4.0][cc-by-nc-nd-4] | open (TCIA) | **avoid** until its TCIA page is read | scans | 2026-11-16, not verified on a primary page |
| CT-RATE | 25,692 chest CTs of 21,304 patients, with reports | [CC BY-NC-SA 4.0][cc-by-nc-sa-4]; commercial use forbidden ([data set](https://huggingface.co/datasets/ibrahimhamamci/CT-RATE)) | registration (gated) | **local only** | scans, documents | 2026-11-16, primary page |
| QIN-HEADNECK (TCIA) | head-and-neck PET/CT with DICOM SR and SEG analysis objects, useful as format samples | an older page says [CC BY 3.0][cc-by-3], a newer one the TCIA data usage policy ([wiki](https://wiki.cancerimagingarchive.net/display/Public/QIN-HEADNECK)) | open | **fetch**; do not ship | scans, intake | 2026-11-16, primary page |

### Slides

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| TCGA and CPTAC slides via IDC | DICOM whole-slide images of every TCGA solid tumor | license per series in IDC metadata; TCGA pathology is CC BY ([licensing](https://learn.canceridc.dev/data/licensing)) | open | **fetch**, attributed | slides | 2026-11-16, primary page |
| CAMELYON16 and CAMELYON17 | 1,399 breast sentinel lymph node slides with metastasis outlines | the official CAMELYON17 page says [CC BY-NC-ND 4.0][cc-by-nc-nd-4]; other pages (FLamby docs, AWS Open Data) say [CC0 1.0][cc0] ([CAMELYON17](https://camelyon17.grand-challenge.org/)) | open (grand-challenge, AWS) | **local only** until the publisher's record is read | slides | 2026-11-16, not verified on a primary page; notes disagree |
| BCSS | breast tissue region masks on 151 TCGA-BRCA slides | [CC0 1.0][cc0]; a citation is asked ([article](https://doi.org/10.1093/bioinformatics/btz083)) | open (figshare links) | **fetch**; models trained on it may ship | slides | 2026-10, earlier check, not re-read |
| NuCLS | nucleus labels on TCGA breast slides | [CC0 1.0][cc0] per one source; other sources say otherwise | open | **avoid** until its own terms are read | slides | 2026-10, earlier check, not re-read; notes disagree |
| MIDOG++ | 11,937 mitotic figures and 14,351 look-alikes in 503 specimens of 7 tumor types (human and canine) | [CC BY 4.0][cc-by-4] per a repository record; the [figshare page](https://springernature.figshare.com/collections/MIDOG_A_Comprehensive_Multi-Domain_Dataset_for_Mitotic_Figure_Detection/6615571) did not load | open | **avoid** until the figshare record is read (then likely fetch) | slides | 2026-11-16, not verified on a primary page |
| NCT-CRC-HE-100K | 100,000 colorectal tissue tiles in 9 classes | [CC BY 4.0][cc-by-4] | open | **fetch** | slides | 2026-10, earlier check, not re-read |
| PANDA | 10,616 prostate biopsies with Gleason labels | the paper says "publicly available for non-commercial research use" ([Nat Med 2022](https://link.springer.com/10.1038/s41591-021-01620-2)); another reading found no terms and expects Kaggle competition terms, which were not read; a paper is not the data owner's terms | registration (Kaggle) | **avoid** until the data's own terms are read | slides | 2026-11-16, not verified on a primary page; notes disagree |
| SPIDER patch data | skin, colorectal, thorax and breast patches | [CC BY-NC 4.0][cc-by-nc-4], gated ([repo](https://github.com/histai/spider)) | registration | **local only** | slides | 2026-11-16, not verified on a primary page |
| PanNuke | typed nucleus labels | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] | open | **local only** | slides | 2026-10, earlier check, not re-read |
| TIGER, BACH, HEROHE, GrandQC data | tissue, lymphocyte and grading sets | non-commercial or no-derivatives terms; each set's exact license was not recorded (read it before use) | open or registration | **local only** | slides | 2026-11-16, not verified on a primary page |

### Text

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| TCGA-Reports | 9,523 OCR'd TCGA pathology reports across cancers, keyed by barcode | [CC BY 4.0][cc-by-4] ([Mendeley Data](https://doi.org/10.17632/hyg5xkznpx.1)) | open | **ship** selected reports, attributed | documents | 2026-10, earlier check, not re-read |
| PMC-Patients (and V2) | patient summaries from PMC case reports; V2 holds 250,294 patients | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] | open (Hugging Face, Figshare) | **local only** | documents, cohort | 2026-11-16, not verified on a primary page |
| Open-Patients | 180,142 case descriptions from four sets | tagged [CC BY-SA 4.0][cc-by-sa-4] on Hugging Face, but it contains PMC-Patients text (CC BY-NC-SA), so the tag is doubtful | open (Hugging Face) | **avoid** until checked | documents | 2026-11-16, not verified on a primary page |

### Serial blood tests

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| Personalis and VHIO serial ctDNA (Zenodo 17496736) | 1,455 plasma samples of 202 patients on immunotherapy, 24 solid tumor types | [CC BY 4.0][cc-by-4] ([Zenodo](https://zenodo.org/records/17496736)) | open | **ship** a derived series for a few patients, attributed, only if the supplementary table holds per-sample values (not yet opened) | ctDNA, timeline, evolution | 2026-11-16, primary page |
| Prostate serial plasma (figshare collection 7799011) | serial plasma copy number and exomes | license not read; see the record on figshare | open | **avoid** until the record's license is read | ctDNA | 2026-11-16, not verified on a primary page |
| EGA non-small-cell lung cancer ctDNA sets | serial plasma sequencing | controlled access; terms set by each data access committee, not read ([EGA](https://ega-archive.org/)) | application | **avoid** | ctDNA | 2026-11-16, not verified on a primary page |
| I-SPY 2 cfDNA | plasma at four time points through neoadjuvant therapy | availability and terms not found | not known | **avoid** | ctDNA | 2026-11-16, not verified on a primary page |

### Survival

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| TCGA Pan-Cancer Clinical Data Resource (TCGA-CDR) | curated overall survival, progression-free interval, disease-specific survival and disease-free interval for 11,160 patients in 33 cancers | open GDC publication supplement; cite Liu et al., Cell 2018 ([DOI](https://doi.org/10.1016/j.cell.2018.02.052)); the article's license not checked | open | **ship** derived endpoints of bundled cases, attributed, once its terms are read on its own page | survival, cohort, treatment lines | 2026-11-16, not verified on a primary page |
| R survival teaching sets (GBSG2, rotterdam, lung) | small survival data sets in R packages and lifelines | licenses not read; see each package's [CRAN](https://cran.r-project.org/) page | open | **avoid** until each package's terms are read | models, survival | 2026-11-16, not verified on a primary page |

## Synthetic data

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| Synthea | rule-based synthetic patients as FHIR R4, C-CDA or CSV; cancer modules for breast, lung, colorectal, acute myeloid leukemia and prostate; tumor biology is thin | code [Apache-2.0][apache], read in the [repo](https://github.com/synthetichealth/synthea)'s license file; the status of generated data rests on its wiki calling it public domain (a search result only) | open: generate locally | **ship** generated bundles, labeled synthetic, once the generated-data statement is read on its own page | intake, synthetic cohort | 2026-11-16, not verified on a primary page |
| mCODE IG examples (STU4) | example oncology FHIR resources: patients, staging, genomics, treatments | HL7 public domain (a CC0 badge, "Distribution Unlimited"); embedded SNOMED CT and LOINC codes keep their own licenses; mCODE is an ASCO trademark ([IG](https://hl7.org/fhir/us/mcode/)) | open | **ship** as test fixtures | intake | 2026-11-16, primary page |
| FHIR Genomics Reporting IG examples (STU3) | example genomic reports and variants | HL7 guides carry CC0 in their footer; this guide's footer was not checked ([IG](https://hl7.org/fhir/uv/genomics-reporting/)) | open | **ship** as test fixtures once its terms are read on its own page | intake, sequencing | 2026-11-16, not verified on a primary page |
| GA4GH Phenopackets v2 cancer example | one bladder cancer phenopacket | schema [BSD-3-Clause][bsd3] per a third-party listing ([docs](https://phenopacket-schema.readthedocs.io/en/2.0.0/cancer-example.html)) | open | **ship** as a fixture, once the LICENSE file is read | intake | 2026-11-16, not verified on a primary page |
| pharmaversesdtm | synthetic trial tables of tumors, measurements and responses (RECIST, iRECIST) | [Apache-2.0][apache] per its CRAN manual (search result only); its CDISC pilot origin not checked | open (CRAN) | **fetch**; never commit a copy (its origin and license have not been read) | response | 2026-11-16, not verified on a primary page |
| GDC dictionary mock submissions | mock case records in `examples/valid/` | [Apache-2.0][apache] ([repo](https://github.com/NCI-GDC/gdcdictionary)) | open | **ship** as fixtures | intake | 2026-11-16, primary page |
| LesionLocator synthetic longitudinal scans | about 700 GB of synthetic follow-up scans with lesions | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] ([repo](https://github.com/MIC-DKFZ/LesionLocator)) | open | **local only** | scans, response | 2026-11-16, primary page |
| The kit's example patients | hand-written synthetic stories in `tumorkit/examples/` | MIT, this repository's [LICENSE](../LICENSE) | open | **ship** | all parts | 2026-11-16, primary page |

## Code systems

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| LOINC | codes for lab tests and observations | Regenstrief's royalty-free LOINC license; ship a short copyright notice naming LOINC and Regenstrief; do not alter LOINC content ([license](https://loinc.org/license/)) | not known (download from loinc.org) | **ship** a code subset under LOINC's notice (beside MIT, not under it), once its terms are read on its own page | labs, intake | 2026-11-16, not verified on a primary page |
| SNOMED CT (full terminology) | clinical terms for findings, sites, procedures | SNOMED International: free in member countries, an affiliate licence elsewhere ([get SNOMED](https://www.snomed.org/get-snomed)) | application (affiliate licence) | **fetch** only from a licensed user's own server; never commit | intake, documents | 2026-11-16, primary page |
| SNOMED CT Global Patient Set | a flat list of SNOMED codes and terms | [CC BY 4.0][cc-by-4] ([GPS](https://snomed.org/gps)) | open | **ship** codes, attributed, once its terms are read on its own page | intake | 2026-11-16, not verified on a primary page |
| ICD-10-CM | U.S. diagnosis codes | NCHS (CDC) under WHO authorization; no explicit public-domain statement found ([CDC](https://www.cdc.gov/nchs/icd/icd-10-cm/index.html)) | open | **ship** a small subset, unmodified, citing NCHS, once its terms are read on its own page | intake, cohort | 2026-11-16, not verified on a primary page |
| ICD-O-3 and ICD-O-3.2 | topography and morphology codes for tumors (such as 8500/3) | WHO (IARC) copyright; WHO's copyright page does not cover ICD-O ([WHO](https://www.who.int/about/policies/publishing/copyright)) | not known | **local only** for a lookup table; record a code a source states as observed | intake, documents | 2026-11-16, not verified on a primary page |
| ICD-11 | WHO disease classification | [CC BY-ND 3.0 IGO][cc-by-nd-3-igo] ([WHO](https://www.who.int/about/policies/publishing/copyright)) | open | **ship** unmodified, cited | intake | 2026-11-16, primary page |
| RxNorm | drug names and RXCUI codes | NLM-created names and RXCUIs are public domain; content from other sources inside carries UMLS restrictions ([terms](https://www.nlm.nih.gov/research/umls/rxnorm/docs/termsofservice.html)) | open | **ship** RXCUIs and RxNorm-sourced names; credit NLM, no endorsement, may be out of date | intake, timeline | 2026-11-16, primary page |
| NCI Thesaurus (NCIt) | vocabulary for diagnoses, stages, drugs and sites | [CC BY 4.0][cc-by-4]; "NCI Thesaurus" is a trademark, so a changed subset may not carry the name ([terms](https://evs.nci.nih.gov/ftp1/NCI_Thesaurus/ThesaurusTermsofUse.htm)) | open: EVS REST, FTP | **ship** a subset, attributed to NCI EVS | intake, documents, evidence | 2026-11-16, primary page |
| CDISC Controlled Terminology | terms for trial data (test codes, response codes) | free without licensing restrictions through NCI EVS ([NCI](https://www.cancer.gov/research/resources/terminology/cdisc)) | open | **ship**, citing CDISC and NCI EVS | response | 2026-11-16, primary page |
| HGNC | approved human gene symbols | [CC0 1.0][cc0]; citation requested ([license](https://www.genenames.org/about/license/)) | open | **ship** | sequencing, omics | 2026-11-16, primary page |
| HGVS nomenclature | how to write a variant (c., p., g.) | text [CC0 1.0][cc0], code and machine-readable files MIT ([HGVS](https://hgvs-nomenclature.org/stable/)) | open | **ship** | sequencing, intake | 2026-11-16, primary page |
| UCUM | codes for units of measure | Regenstrief UCUM licence v1.1: royalty-free, no changes and no derivative works ([license](https://ucum.org/license)) | open | **ship** unchanged codes or the unchanged table, with the notice | labs, intake | 2026-11-16, primary page |
| OncoTree | cancer type tree used by cBioPortal | [CC BY 4.0][cc-by-4] per a mirror; the official page did not load ([repo](https://github.com/cBioPortal/oncotree)) | open: API | **fetch** from the OncoTree API | intake, cohort | 2026-11-16, not verified on a primary page |
| ATC/DDD | drug classification and defined daily doses | WHOCC: no copying or distribution for commercial purposes, no changes, credit required ([terms](https://atcddd.fhi.no/copyright_disclaimer/)) | open: web lookup | **local only** (MIT allows commercial reuse, which these terms forbid) | timeline | 2026-11-16, primary page |
| MedDRA codes (inside CTCAE) | adverse-event term codes | MedDRA is licensed; terms not read ([MedDRA](https://www.meddra.org/)) | registration | **avoid**; ship CTCAE term names, not their MedDRA codes | labs | 2026-11-16, not verified on a primary page |
| HemOnc spreadsheet (HemOnc_Terminology.xls) | regimens and their component drugs | [CC BY-NC 4.0][cc-by-nc-4] ([about](https://evs.nci.nih.gov/ftp1/HemOnc/About.html)) | open: NCI EVS FTP | **local only**; use NCIt for drugs and keep regimen names as cited free text | timeline, treatment lines | 2026-11-16, primary page |
| HemOnc full ontology (OHDSI vocabulary) | the regimen ontology in OHDSI Athena | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] (2018 paper); the OHDSI vocabulary license forbids use in systems for direct or indirect patient care | registration (Athena) | **avoid** | timeline, treatment lines | 2026-11-16, not verified on a primary page |
| OHDSI Athena vocabularies (for OMOP) | concept ids for OMOP exports | mixed licenses, one per vocabulary ([Athena](https://athena.ohdsi.org/)) | registration | **local only** | intake | 2026-11-16, not verified on a primary page |

## Staging, grading and response criteria

A rule is a method, and copyright does not cover a method ([17 U.S.C. 102(b)][usc102]); the text,
tables and figures that describe it are covered. So **ship** here means: the rule written in the
kit's own words and code, with the citation, and none of the source's tables or prose. Where an
owner sells the content itself (AJCC, UICC), the kit records the value a report states and
computes nothing.

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| AJCC TNM (8th edition, Version 9 protocols) | T, N, M categories and stage groups | sold by AJCC (ACS) through Staging Online and an API; ACS forbids putting its content into third-party tools without written permission ([AJCC](https://www.facs.org/quality-programs/cancer-programs/american-joint-committee-on-cancer/)) | subscription | **avoid** the tables; record a stated stage such as "pT2 N1 M0" as observed | documents, intake | 2026-11-16, primary page |
| UICC TNM (9th edition) | TNM classification, effective 2026-01-01 | a Wiley book; licensing by agreement with UICC ([UICC](https://www.uicc.org/news-and-updates/25-7-announcements/9th-edition-uicc-tnm-classification-malignant-tumours-now-available)) | subscription | **avoid** the tables; record a stated stage only | documents, intake | 2026-11-16, primary page |
| SEER EOD 2018 and Summary Stage 2018 | registry extent-of-disease coding; summary stage (in situ, localized, regional, distant) | SEER; its Java staging client is modified BSD; EOD-derived TNM uses AJCC logic ([SEER](https://seer.cancer.gov/tools/staging/eod/)) | key (SEER API) | **fetch** through the SEER API; never bundle EOD-derived AJCC tables; record a stated summary stage | documents | 2026-11-16, not verified on a primary page |
| FIGO 2023 endometrial, FIGO 2018 cervix | gynecologic cancer stages (2023 adds molecular classes) | Berek et al., Int J Gynaecol Obstet 2023; [CC BY 4.0][cc-by-4] per a copy seen in search, not on the publisher's page ([DOI](https://doi.org/10.1002/ijgo.14923)) | open | **avoid** computing it until the license is read on the publisher's page; record a stated stage | documents | 2026-11-16, not verified on a primary page |
| Ann Arbor and Lugano staging; Lugano response with the Deauville scale | lymphoma stage and response | method ([17 U.S.C. 102(b)][usc102]); cite Cheson et al., J Clin Oncol 2014, and Barrington et al. 2014 for Deauville | journal article | **ship** the rule in own words | response, imaging | 2026-11-16, not verified on a primary page |
| ISS and R-ISS | myeloma stage from beta-2-microglobulin, albumin, LDH and FISH risk | method ([17 U.S.C. 102(b)][usc102]); cite Greipp et al. 2005 and Palumbo et al. 2015 | journal article | **ship** the rule; each threshold a literature source | labs | 2026-11-16, not verified on a primary page |
| Gleason and ISUP grade groups | prostate grade groups 1 to 5 from Gleason patterns | method ([17 U.S.C. 102(b)][usc102]); cite Epstein et al., Am J Surg Pathol 2016 | journal article | **ship** the mapping | documents | 2026-11-16, not verified on a primary page |
| Nottingham grade | breast grade 1 to 3 from tubules, pleomorphism and mitoses; breast files only | method ([17 U.S.C. 102(b)][usc102]); cite Elston and Ellis, Histopathology 1991; mitotic cut-offs depend on field area, so take them as inputs | journal article | **ship** the scoring | documents | 2026-11-16, not verified on a primary page |
| RECIST 1.1 | solid tumor response from target lesion diameters | the RECIST Working Group says RECIST is freely available; text extracts only for non-commercial use with the source ([RECIST](https://recist.eortc.org/)); cite Eisenhauer et al. 2009 | open (site) | **ship** own code and words; never the paper's tables or the site's text | response, imaging | 2026-11-16, primary page |
| iRECIST | RECIST for immunotherapy (unconfirmed, then confirmed progression) | method; its authors call it data-handling guidance, not validated criteria ([page](https://recist.eortc.org/?p=91)); cite Seymour et al. 2017 | open (site) | **ship** as a layer on RECIST 1.1, labeled as guidance | response | 2026-11-16, not verified on a primary page |
| mRECIST (liver cancer) | response from viable, enhancing tumor diameters | method; cite Lencioni and Llovet 2010 ([PDF](https://imaging.cancer.gov/clinical_trials/docs/mRECIST%20for%20HCC%202010.pdf)) | open | **ship** the rule | response | 2026-11-16, primary page |
| RANO 2.0 | brain tumor response; baseline is the post-radiotherapy MRI | method; the journal text is by subscription ([DOI](https://doi.org/10.1200/JCO.23.01059)) | subscription | **ship** the rule in own words | response | 2026-11-16, not verified on a primary page |
| IMWG response | myeloma response from M-protein and free light chain series | method ([17 U.S.C. 102(b)][usc102]); cite Kumar et al., Lancet Oncol 2016 | journal article | **ship** as a lab-series rule | labs | 2026-11-16, not verified on a primary page |
| EGTM breast tumor-marker recommendations | rise rules for serial CA 15-3, CEA and CA 27.29; breast files only; the kit's labs workbench applies one | a published recommendation, cited, its text not copied: EGTM breast cancer recommendations, Molina et al., Tumour Biol 2005 ([EGTM](https://egtm.eu/)) | journal article | **ship** the rule in own words | labs | 2026-11-16, not verified on a primary page |
| PCWG3 PSA progression | prostate PSA rise above the lowest value, confirmed | method ([17 U.S.C. 102(b)][usc102]); cite Scher et al., J Clin Oncol 2016 | journal article | **ship** as a lab rule | labs | 2026-11-16, not verified on a primary page |
| GCIG CA-125 response | ovarian CA-125 fall, confirmed after 28 days | method ([17 U.S.C. 102(b)][usc102]); cite Rustin et al., Int J Gynecol Cancer 2011 | journal article | **ship** as a lab rule | labs | 2026-11-16, not verified on a primary page |
| PERCIST | PET response from SUL peak change | method ([17 U.S.C. 102(b)][usc102]); cite Wahl et al., J Nucl Med 2009 | journal article | **ship** the rule; needs SUV values from a read | response, imaging | 2026-11-16, not verified on a primary page |
| ECOG performance status | patient function, 0 to 5 | public domain, free for public use; when printed, give the name above, the Oken 1982 citation below and ECOG-ACRIN's credit line ([ECOG-ACRIN](https://ecog-acrin.org/resources/ecog-performance-status/)) | open | **ship** | intake, timeline | 2026-11-16, primary page |
| Karnofsky performance status | patient function, 0 to 100 | method ([17 U.S.C. 102(b)][usc102]); cite Karnofsky and Burchenal 1949 | journal article | **ship** the scale with descriptions in own words | intake, timeline | 2026-11-16, not verified on a primary page |
| CTCAE v5.0 and v6.0 | adverse event grades; v6.0 published July 2025 | NCI CTEP; v5.0 public domain per a mirror citing HHS; v6.0 status not found ([FAQ](https://dctd.cancer.gov/research/ctep-trials/for-sites/adverse-events/ctcae-v6-faq.pdf)) | open | **ship** term names and grade text, cited, once its terms are read on its own page; never the MedDRA codes | labs | 2026-11-16, not verified on a primary page |

## Models

Model rows say what kind of model it is first: pathology, radiology or language. A model that is
**fetch** is downloaded by the person who runs it; the repository holds its id and revision.

### Permissive licenses (MIT, Apache-2.0, BSD, ECL-2.0)

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| GigaPath-Flash (`prov-gigapath/prov-gigapath-flash`) | pathology: tile encoder (ViT-S/16, 384-d) and slide encoder; runs on CPU | [Apache-2.0][apache]; the card puts any deployed use out of scope ([model](https://huggingface.co/prov-gigapath/prov-gigapath-flash)) | registration (gate: contact details) | **fetch**; offline only, a hosted app shows precomputed results | slides | 2026-11-16, primary page (the license); the deployed-use clause is from the 2026-10 check, not re-read |
| DistillPath IS16 HOpt0 (`RamonK/DistillPath-IS16-HOpt0`) | pathology: ViT-S/16 tile encoder distilled from H-optimus-0 on 6,000 TCGA slides; a preprint from a personal account | [Apache-2.0][apache] ([card](https://huggingface.co/RamonK/DistillPath-IS16-HOpt0)) | open (no gate mentioned) | **fetch** | slides | 2026-11-16, primary page |
| Midnight-12k (`kaiko-ai/midnight`) | pathology: ViT-g tile encoder trained on TCGA slides; needs a GPU in practice | [MIT][mit] ([model](https://huggingface.co/kaiko-ai/midnight)) | open (ungated) | **fetch** | slides | 2026-11-16, primary page |
| Hibou-B, Hibou-L (`histai/hibou-b`, `histai/hibou-L`) | pathology: ViT-B and ViT-L tile encoders; remote code, pin a revision | [Apache-2.0][apache] | registration (gate: contact details) | **fetch** | slides | 2026-10, earlier check, not re-read |
| H-optimus-0 (`bioptimus/H-optimus-0`) | pathology: ViT-g tile encoder; GPU | [Apache-2.0][apache]; the gate says it is not reviewed by any regulator | registration (institutional email) | **fetch** | slides | 2026-10, earlier check, not re-read |
| Virchow v1 (`paige-ai/Virchow`) | pathology: ViT-H tile encoder; GPU | [Apache-2.0][apache] plus card terms: not for diagnosis or treatment of real patients | registration (institutional email) | **fetch** | slides | 2026-10, earlier check, not re-read |
| QuiltNet-B-32 (`wisdomik/QuiltNet-B-32`) | pathology: CLIP ViT-B/32 for tiles and text queries; CPU | [MIT][mit]; the card puts any deployed use out of scope | open (ungated) | **fetch**; offline only, a hosted app shows precomputed results | slides | 2026-10, earlier check, not re-read |
| KEEP (`Astaxanthin/KEEP`) | pathology: ViT-L vision-language model for zero-shot tile queries | [MIT][mit] | open (ungated) | **fetch** | slides | 2026-10, earlier check, not re-read |
| HistoQC | pathology: slide quality control (blur, pen, folds) with reasons | BSD-3-Clause-Clear ([repo](https://github.com/choosehappy/HistoQC)) | open | **fetch** as an optional dependency | slides | 2026-10, earlier check, not re-read |
| StarDist `2D_versatile_he` | pathology: nucleus segmentation on H&E; CPU | code [BSD-3-Clause][bsd3]; weights trained on MoNuSeg (terms not re-read) and TNBC (CC BY 4.0) | open | **fetch**; read MoNuSeg's terms before publishing masks | slides | 2026-10, earlier check, not re-read |
| InstanSeg | pathology: nucleus and cell segmentation | code [Apache-2.0][apache]; the repo page states neither the H&E weights' license nor their training data's terms ([repo](https://github.com/instanseg/instanseg)) | open | **avoid** until the weights' license is read (unlike Cellpose 4, no term is known at all) | slides | 2026-11-16, not verified on a primary page |
| TotalSegmentator v2 | radiology: CT and MR organ segmentation, plus lung nodule, liver lesion and kidney cyst tasks; DICOM SEG output; about 70 s per CT on CPU | [Apache-2.0][apache] for the open tasks (total, total_mr, lung_nodules, kidney_cysts, liver_lesions); other tasks need a licence; brain_aneurysm is CC BY-NC ([repo](https://github.com/wasserth/TotalSegmentator)) | open (open tasks) | **fetch**, open tasks only | scans, response | 2026-11-16, primary page |
| MedSAM ViT-B (`wanglab/medsam-vit-base`) | radiology: lesion contour on a 2D image from a box | [Apache-2.0][apache] | open (ungated) | **fetch** | scans | 2026-10, earlier check, not re-read |
| SAM 2.1 (`facebook/sam2.1-hiera-large`) | radiology: general promptable segmentation | [Apache-2.0][apache] | open (ungated) | **fetch** | scans | 2026-10, earlier check, not re-read |
| mammoscreen and mammo-crop (`ianpan/mammoscreen`, `ianpan/mammo-crop`) | radiology: mammography cancer score and density per breast | [Apache-2.0][apache]; trained on CBIS-DDSM and RSNA 2023 data (RSNA's terms not read) | open (ungated) | **fetch** | scans | 2026-10, earlier check, not re-read |
| MONAI breast density (`MONAI/breast_density_classification`) | radiology: BI-RADS density A to D per mammogram | [Apache-2.0][apache] (the bundle's LICENSE file) | open (ungated) | **fetch** | scans | 2026-10, earlier check, not re-read |
| Mirai | radiology: 5-year breast cancer risk from a four-view mammogram | [MIT][mit] | open | **fetch** | scans | 2026-10, earlier check, not re-read |
| Pillar0 (BreastMRI, chest and abdomen CT) | radiology: volumetric exam embeddings; a preprint with internal evaluation only | [ECL-2.0][ecl2] | registration (name and organization) | **fetch** | scans | 2026-10, earlier check, not re-read |
| Merlin (`stanfordmimi/Merlin`) | language: 3D CT vision-language model for reports and disease prediction | [MIT][mit]; training-data terms not read ([model](https://huggingface.co/stanfordmimi/Merlin)) | open (ungated) | **fetch** | scans, documents | 2026-11-16, primary page |
| OpenMed ZeroShot NER Oncology Base 220M | language: zero-shot entity spans in report text | [Apache-2.0][apache] | open (ungated) | **fetch**; run locally on report text | documents | 2026-10, earlier check, not re-read |
| OpenMed NER OncologyDetect 278M | language: cancer, organ and gene entities in text | [Apache-2.0][apache] | open (ungated) | **fetch** | documents | 2026-10, earlier check, not re-read |
| Granite-Docling 258M (`ibm-granite/granite-docling-258M`) | language: scanned PDF pages to text | [Apache-2.0][apache] | open (ungated) | **fetch** | documents, intake | 2026-10, earlier check, not re-read |

### Attribution (CC BY 4.0)

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| WSInfer breast tumor and pan-cancer TIL models (`kaczmarj/...`) | pathology: tumor-versus-other map (breast) and lymphocyte map (23 TCGA cancers) | [CC BY 4.0][cc-by-4]; trained on TCGA slides | open (ungated) | **fetch**; credit it on the page | slides | 2026-10, earlier check, not re-read |
| ULS23 baseline | radiology: CT lesion segmentation from a click or box; GPU preferred | weights [CC BY 4.0][cc-by-4] ([Zenodo](https://zenodo.org/records/10665106)) | open | **fetch** | scans, response | 2026-10, earlier check, not re-read |

### Share-alike (CC BY-SA 4.0)

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| MedSAM2 (`wanglab/MedSAM2`) | radiology: promptable segmentation of 3D scans and video (CT, MRI, ultrasound) | [CC BY-SA 4.0][cc-by-sa-4]: changed weights must be shared under the same license ([model](https://huggingface.co/wanglab/MedSAM2)) | open (ungated) | **fetch**; never change and ship the weights | scans, response | 2026-11-16, primary page |

### Use-restricted terms

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| Path Foundation (`google/path-foundation`) | pathology: ViT-S tile encoder | Health AI Developer Foundations terms; the restrictions pass on to fine-tuned weights ([model](https://huggingface.co/google/path-foundation)) | registration (click-through) | **local only** (one reading said fetch) | slides | 2026-10, earlier check, not re-read; notes disagree |
| MedGemma 1.5 4B (`google/medgemma-1.5-4b-it`) | language: image and report model (2D, some 3D, slide patches); outputs preliminary | Health AI Developer Foundations terms ([card](https://huggingface.co/google/medgemma-1.5-4b-it)) | registration (click-through) | **local only** (one reading said fetch and run locally); label every output a model inference or hypothesis | documents, scans | 2026-11-16, primary page; notes disagree |
| MedGemma 27B (`google/medgemma-27b-it`) | language: larger image-text model; GPU | Health AI Developer Foundations terms ([model](https://huggingface.co/google/medgemma-27b-it)) | registration (gate) | **local only** | documents, scans | 2026-11-16, primary page |
| SAM 3 (`facebook/sam3`) | radiology: text- and box-prompted segmentation of general images | SAM License: royalty-free use, change and redistribution with the license attached; trade-control and military-use exclusions ([model](https://huggingface.co/facebook/sam3)) | registration (manual review) | **local only** | scans, slides | 2026-10, earlier check, not re-read |
| NV-Segment-CT and CTMR (VISTA3D) | radiology: many-class CT and MR segmentation; NVIDIA GPU | NVIDIA Open Model License or non-commercial terms (the link is [NVIDIA's organization page](https://huggingface.co/nvidia); find the model card there) | open (see the card) | **local only** | scans | 2026-10, earlier check, not re-read |
| NV-Reason-CT | language: chest and abdomen CT vision-language model, 4.7B | OpenMDW-1.1, research and education only (the link is [NVIDIA's organization page](https://huggingface.co/nvidia); find the model card there) | open (see the card) | **local only** | scans, documents | 2026-10, earlier check, not re-read |

### Non-commercial or no-derivatives

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| H0-mini (`bioptimus/H0-mini`) | pathology: ViT-B distilled from H-optimus-0 | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] ([model](https://huggingface.co/bioptimus/H0-mini)) | registration (manual review) | **local only** | slides | 2026-11-16, primary page |
| RudolfV 2 (2, 2-B, 2-S) | pathology: tile encoders | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] plus terms: academic research only, no clinical or commercial use, never used to train a model that approximates it or any general pathology model ([card](https://huggingface.co/Aignostics/RudolfV-2)) | registration (academic email, review) | **avoid** (one reading allows local research use, never as a teacher) | slides | 2026-11-16, primary page; notes disagree |
| Mettle (`slideflow-labs/Mettle`) | pathology: H-optimus-0 derivative | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] per a search result | not known | **local only** | slides | 2026-11-16, not verified on a primary page |
| UNI2-h, CONCH (v1, v1.5, CONCH-Z), Virchow2, H-optimus-1, MUSK, TITAN, Prism, Prism2, Phikon-v2 | pathology: tile, slide and vision-language encoders | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] or Owkin's non-commercial license; the gates count models trained on their outputs as derivatives | registration (mostly institutional email) | **local only** | slides | 2026-10, earlier check, not re-read |
| GPFM (`majiabo/GPFM`) | pathology: ViT-L tile encoder distilled from UNI, CONCH and Phikon | the Hugging Face tag says MIT, the official repository says [CC BY-NC-ND 4.0][cc-by-nc-nd-4], and its teachers' terms count it as a derivative: treated as CC BY-NC-ND 4.0 | open (ungated) | **local only** | slides | 2026-10, earlier check, not re-read |
| SPIDER organ models (`histai/SPIDER-*-model`) | pathology: patch classifiers for skin, colorectal, thorax, breast | [CC BY-NC 4.0][cc-by-nc-4], research only ([repo](https://github.com/histai/spider)) | registration (gated) | **local only** | slides | 2026-11-16, not verified on a primary page |
| HistoPLUS (`owkin/histoplus`) | pathology: cell detection and typing | [CC BY-NC-ND 4.0][cc-by-nc-nd-4] ([card](https://huggingface.co/owkin/histoplus)) | registration (gated) | **local only** | slides | 2026-11-16, primary page |
| GrandQC | pathology: tissue and artifact segmentation | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] | open | **local only** | slides | 2026-10, earlier check, not re-read |
| Cellpose 4 (cpsam, cpsam_v2, cpdino) | pathology: generalist cell segmentation (H&E not mentioned) | code [BSD-3-Clause][bsd3]; weights' license not stated; its README says every model is trained on CC BY-NC data ([repo](https://github.com/MouseLand/cellpose)) | open | **local only**, because its training data is known to be non-commercial | slides | 2026-11-16, primary page |
| CellViT++ | pathology: nucleus detection and typing; 24 GB GPU | "Apache 2.0 with the Commons Clause": no selling or commercial exploitation; some checkpoints may not be shared ([LICENSE](https://raw.githubusercontent.com/TIO-IKIM/CellViT-plus-plus/main/LICENSE)) | open | **local only**; never share its checkpoints | slides | 2026-11-16, primary page |
| HoVer-Net, CellViT-Hibou | pathology: typed nucleus segmentation | code [MIT][mit]; PanNuke-trained weights [CC BY-NC-SA 4.0][cc-by-nc-sa-4] | open | **local only** | slides | 2026-10, earlier check, not re-read |
| BiomedParse | radiology: many-class biomedical segmentation | [CC BY-NC-SA 4.0][cc-by-nc-sa-4] | open (see the card) | **local only** | scans | 2026-10, earlier check, not re-read |
| nnInteractive (`MIC-DKFZ/nnInteractive`) | radiology: 3D promptable segmentation from points, scribbles, boxes; about 10 GB GPU | code [Apache-2.0][apache]; weights [CC BY-NC-SA 4.0][cc-by-nc-sa-4] ([repo](https://github.com/MIC-DKFZ/nnInteractive)) | open | **local only** | scans | 2026-11-16, primary page |

### License unknown or copyleft

| Name | What it is | License or terms | Access | Verdict | Serves | Checked |
|---|---|---|---|---|---|---|
| CT-CLIP, CT-CHAT | language: chest CT vision-language models trained on CT-RATE | training data [CC BY-NC-SA 4.0][cc-by-nc-sa-4], commercial use forbidden; the weights' license is not on the data set page ([data set](https://huggingface.co/datasets/ibrahimhamamci/CT-RATE)) | registration (gated) | **avoid** until the weights' license is read | scans, documents | 2026-11-16, not verified on a primary page |
| ANTONI-α | language: slide question answering built on MedGemma 4B | weights' license not found; probably inherits the Health AI Developer Foundations terms ([preprint](https://arxiv.org/abs/2512.17326)) | not known | **avoid** until the license is read | slides | 2026-11-16, not verified on a primary page |
| LesionLocator | radiology: zero-shot lesion segmentation and tracking across follow-up scans | code [GPL-3.0][gpl3]; weights' license not stated (Zenodo 15174217) ([repo](https://github.com/MIC-DKFZ/LesionLocator)) | open | **avoid** until the weights' license is read; GPL code would run as a separate process, never imported | scans, response | 2026-11-16, not verified on a primary page |
| OpenPath | pathology: ViT-g tile encoder trained on public data only | [Apache-2.0][apache] per a search result; no paper or model card yet | not known | **avoid** until a paper and a card exist | slides | 2026-11-16, not verified on a primary page |
| uniGradICON 1.0.3 | radiology: deformable registration of scans | code and weights' license not stated; the PyPI field is empty ([PyPI](https://pypi.org/project/unigradicon/)) | open (PyPI) | **avoid** until the license is read | scans, response | 2026-11-16, not verified on a primary page |

## Rules these verdicts lead to

- **No licensed staging tables are shipped.** A stage is recorded only as a report states it,
  labeled observed. The kit never computes an AJCC or UICC stage group, and computes FIGO 2023
  only once its license is read.
- **Guideline text is never copied and never given to a language model.** NCCN's license forbids
  AI use outright; for ESMO and the rest, cite and link.
- **Share-alike data is kept in separate files from MIT code, under its own license, or not
  shipped** (ChEMBL, ClinPGx, MSigDB KEGG_MEDICUS sets, MedSAM2 weights).
- **A study imported from cBioPortal carries its own license text.** The portal's default does
  not cover a study that says otherwise (MSK-CHORD is CC BY-NC-ND).
- **The output of a local-only model is local only.** Its embeddings, maps, masks, trained heads
  and numbers stay on the machine that made them. Several gates count a model trained on those
  outputs as a derivative.
- **A hosted app runs no model whose terms forbid deployment** (GigaPath-Flash and QuiltNet put
  any deployed use out of scope); it shows results computed beforehand.
- **Identifiers from an avoided source are dropped** when another service returns them (COSMIC
  and HGMD ids in Ensembl or MyVariant results).

## Before using a source

1. Read its terms on its own page on the day you start using it.
2. Write that date and "primary page" in its row here. Add the row if the source is missing.
3. If the terms cannot be found, its verdict is **avoid** until they are.
4. A row marked "not verified on a primary page" is a lead, not a permission.

[cc0]: https://creativecommons.org/publicdomain/zero/1.0/
[cc-by-4]: https://creativecommons.org/licenses/by/4.0/
[cc-by-3]: https://creativecommons.org/licenses/by/3.0/
[cc-by-sa-3]: https://creativecommons.org/licenses/by-sa/3.0/
[cc-by-sa-4]: https://creativecommons.org/licenses/by-sa/4.0/
[cc-by-nc-4]: https://creativecommons.org/licenses/by-nc/4.0/
[cc-by-nc-sa-3]: https://creativecommons.org/licenses/by-nc-sa/3.0/
[cc-by-nc-sa-4]: https://creativecommons.org/licenses/by-nc-sa/4.0/
[cc-by-nc-nd-4]: https://creativecommons.org/licenses/by-nc-nd/4.0/
[cc-by-nd-3-igo]: https://creativecommons.org/licenses/by-nd/3.0/igo/
[odbl]: https://opendatacommons.org/licenses/odbl/
[apache]: https://www.apache.org/licenses/LICENSE-2.0
[mit]: https://opensource.org/license/mit
[bsd3]: https://opensource.org/license/bsd-3-clause
[gpl3]: https://www.gnu.org/licenses/gpl-3.0.html
[artistic]: https://opensource.org/license/artistic-2-0
[ecl2]: https://opensource.org/license/ecl-2-0
[usc102]: https://www.law.cornell.edu/uscode/text/17/102
