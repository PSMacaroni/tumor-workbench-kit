# Sequencing

The sequencing workbench reads every active `sequencing` entry of a file, for any cancer. It
shows each variant across samples, how well each is supported, what a source reports emerging
under the recorded treatments, copy number, mutational burden and pathways. Nothing here
recommends a treatment or a test: it shows what the record and the cited source state, for
clinician review.

Code: `tumorkit/workbench/sequencing.py` (variants, ladder, watch list, the grid across samples,
findings and alerts), `tumorkit/workbench/genome.py` (copy number, ploidy, burden, allele
fractions, pathways, search), `tumorkit/workbench/sequencing_data.py` (rows keyed by cancer),
`app/views/sequencing.py`. Routes: `variants` (VCF, MAF) and `copy_number` (segments, gene-level
tables). Adapted from MuFFLe++ `workbench/genomics.py` and `workbench/genome.py` (MIT).

## What it reads

| Key | Used for |
|---|---|
| `variants[{gene, change, consequence, vaf, alt, depth}]` | every view; the interval needs `alt` and `depth` |
| `sample_type` | tissue, plasma, other; absent means not stated, never tissue |
| `panel`, `tracked` | "not detected" only where the sample looked |
| `counts`, `territory_mb`, `assay` | burden |
| `purity`, `ploidy`, `estimates_source` | clonal range, cancer cell fraction, ploidy check |
| `copy_number[{gene, copies, call, chrom, start}]`, `segments` | copy number |
| `evidence` entries (CIViC, Ensembl VEP) | the ladder, the watch list, search |

Evidence entries are saved in the file by the Evidence page; this workbench never fetches.

## The views and their labels

| View | Label | Rule and source |
|---|---|---|
| Variants: first and last seen, allele fraction | observed | as the file reports |
| Allele-fraction interval | model inference | Wilson score interval, 95% (Wilson 1927) |
| Across samples | observed | detected; not detected only where the panel covered the gene or the assay tracked the variant; blank = not covered or not stated, never absent |
| Evidence ladder | observed, hypothesis, model inference | five rungs: detected, interpreted (CIViC), predicted effect (VEP; AlphaMissense only as VEP returns it, "not approved for clinical use"), therapy evidence, resistance |
| What to watch | hypothesis | the cancer's rows in `sequencing_data.WATCH` whose drug class was given (breast: PADA-1, SERENA-6), and CIViC resistance items naming a recorded drug |
| Clonal range, cell fraction | model inference | the ABSOLUTE relation (Carter et al. 2012); needs purity, the gene's copies and read counts; never for plasma |
| Copy-number call | observed (copies); the file's own call wins | deep deletion 0 copies (Van Loo 2010); loss, gain and amplification at twice the ploidy: placeholders; five levels as in GISTIC (Mermel 2011) |
| Ploidy check | model inference | the median gene copy number against the stated ploidy; 1.5-fold apart: placeholder |
| Burden | observed counts, model-inference rate | passed calls per Mb of the stated territory, else 38 Mb for an exome (Chalmers 2017); KEYNOTE-158's 10 per Mb (Marabelle 2020, non-breast cohorts) shown, never applied |
| Pathways | hypothesis | `tumorkit.genesets.PATHWAYS[cancer]` with what each paper reports; a cancer with no row gets none |

## Findings and alerts

Finding keys: `seq:<gene>:<change>`, `seq:cn:<gene>`, `seq:burden:<sample>`,
`seq:pathway:<name>`. Alert keys: `seq:<gene>:<change>:new` (first seen after the first tissue or
not-stated sample; a plasma sample is left to the ctDNA workbench), `seq:cn:<gene>:<call>`
(amplification or deep deletion), `seq:ploidy:<sample>`.

Copy-number findings and alerts are raised only for genes of interest: the cancer's pathway
genes, genes with a sequenced variant, and genes of saved evidence entries. A gene-level table
holds thousands of genes; the page lists the altered ones and counts the rest.

## The routes

`variants`: an annotated VCF (VEP CSQ or SnpEff ANN) or a MAF. VCF read counts from FORMAT `AD`
and `DP` of the tumor column, else `AF` (a fraction; a value above 1 is refused as possibly
percent); the tumor column is the only sample, else the `tumor_sample` option, else
`##tumor_sample=`; two samples and none named are refused. Strelka tier counts and
multi-allelic records are not read (said in a note). MAF: `t_depth`, else `t_ref_count +
t_alt_count`. Writes `counts` and `genome_build` (GRCh37 or GRCh38, from `##reference=` or
`NCBI_Build`). Options: sample type, site, territory (Mb), tumor sample. A plasma sample opens
the ctDNA workbench. An empty panel is read as not stated: every gene is kept and the panel is
written as null.

`copy_number`: IGV/DNAcopy SEG and GDC segment files (log2 ratios), GDC ASCAT segments (copies),
GDC gene-level copy number (copies), cBioPortal discrete calls (wide or long, -2 to 2). One sample
per import; positions as the file gives them, a `chr` prefix dropped; at most 50,000 segments and
25,000 genes. Options: date, sample, sample type, purity, ploidy, the method behind them.

## Left out

AlphaMissense, COSMIC, OncoKB and Cancer Hotspots tables; cohort percentiles (no reference
cohort); MuFFLe++'s 16-gene driver list (no source); gene calls from segments (a log2 ratio needs
purity and ploidy); fusions; plasma calls (the ctDNA workbench); clonal order (evolution).
