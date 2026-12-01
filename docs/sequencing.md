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
| Clonal range, cell fraction | model inference | the ABSOLUTE relation (Carter et al. 2012); needs purity, the gene's copies (at least 1) and read counts; the cell fraction with its range at the Wilson bounds; never for plasma. Copies and purity come from the variant test, else from the one copy-number test of the same sample and date; segments give no copies at a gene (copies are never derived from a log2 ratio) |
| Copy-number call | observed: the file's own call, and 0 copies; model inference: the rule's other calls | deep deletion 0 copies (Van Loo 2010); loss, gain and amplification at twice the ploidy: placeholders; five levels as in GISTIC (Mermel 2011); the unrounded copies are shown beside the call |
| One copy-number result per gene | as its calls | `genome.cn_results`, read by the findings, the alerts, the pathway map and the search alike: see "Copy number across tests" below |
| Ploidy | model inference | the stated ploidy, else the median rule (the median gene copy number, only from a table of at least 500 genes on 10 chromosomes: placeholder), else not stated and no call by the rule; two estimates 1.5-fold apart: placeholder |
| Burden | observed counts, model-inference rate | protein-altering calls that passed the file's filter (counted before any panel filter) per Mb of the stated territory, else 38 Mb for an exome (Chalmers 2017), with a 95% Poisson interval (exact, Garwood 1936, up to 2,000 calls; Byar's approximation above, Breslow and Day 1987); a MAF with no FILTER column counts every record and says so; KEYNOTE-158's 10 per Mb (Marabelle 2020, non-breast cohorts, an assay that also counts synonymous calls) shown, never applied |
| Pathways | hypothesis | `tumorkit.genesets.PATHWAYS[cancer]` with what each paper reports; mutation status (measured only where a panel lists the gene or a variant in it was reported) and the gene's copy number in words (every test that carries it) kept apart, else not measured; a gene whose copy number is not one result (tests that differ, no call, a neutral result beside another test's change) is listed with every test and never as "not altered"; a cancer with no row gets none, and the page says so |

## Copy number across tests

A file may hold several copy-number tests. Each gene is read on its own, across every active
test and sample, by one rule (`genome.cn_results`), and one sentence (`genome.cn_text`) says the
result with every test that carries the gene. The findings, the alerts, the pathway map and the
search all use that result and that sentence.

1. A row with no call is not a result. A test that gives copies and no call ("measured, not
   called") never replaces a called result: it is named beside it with its copies and entry id.
2. The latest dated test that calls the gene gives its result. An undated test is used only for a
   gene no dated test calls, and the text says "from an undated test".
3. Two or more tests that call the gene on that date are a tie. When their calls are equal, that
   call is the result, every entry id is named and the copies are a range when they differ
   ("amplification (8 to 9 copies), the same in 2 tests on 2026-02-01 (e0002, e0003)"). When
   their calls differ, no result is picked and each test's call is given ("e0002 loss (1 copy),
   e0003 amplification (9 copies) on 2026-02-01; the tests differ and none is picked").
4. Every other call is kept beside the result: "earlier: e0001 loss (1 copy) on 2026-01-01",
   "undated, not used: e0005 gain". So a change that an active test calls is always said, also
   when a later test calls the gene neutral; such a gene is not counted as altered and is never
   called "not altered".

The invariant behind this is tested on small enumerated files
(`tests/test_copy_number_safety.py`): every call of -2, -1, 1 or 2 that an active test holds is
in a finding, in the gene's pathway row and in the search answers for the gene and for the
call's word.

## Findings and alerts

Finding keys: `seq:<gene>:<change>`, `seq:cn:<gene>`, `seq:cn:others:<entry id>` (one test) or
`seq:cn:others:<date>:<entry id>+<entry id>` (tests tied on one date), `seq:burden:<entry id>`,
`seq:pathway:<name>`. Alert keys: `seq:<gene>:<change>:new` (first seen after the first tissue or
not-stated sample; a plasma sample is left to the ctDNA workbench; `sequencing.first_seen_later`
returns these observations), `seq:cn:<gene>:<call>` (amplification or deep deletion),
`seq:ploidy:<entry id>`. Every key is unique within a file.

`seq:cn:<gene>` is raised for a gene of interest that any active test calls changed: the cancer's
pathway genes, genes with a sequenced variant, and genes of saved evidence entries. Its text is
the gene's sentence, so tied tests, earlier calls and tests with no call are in it. A gene-level
table holds thousands of genes, so the genes outside that set get one finding per group of tests
that give their result (one test, or the tests tied on one date). Each gene is counted once, by
its result: amplified or deeply deleted, gained or lost, tests that differ, and neutral here but
changed in another test. The first five of each part are named with what each test calls; the
rest are counted, and the search answers for any one of them.

`seq:cn:<gene>:<call>` is raised when the gene's result is an amplification or a deep deletion,
also when tied tests share it. When tied tests differ and one of them calls an amplification or
a deep deletion, the alert is still raised: its text starts "<gene> amplification in a tie" and
its trust is weak. A call that a later called test replaced raises no alert; the finding names
it.

## The routes

`variants`: an annotated VCF (VEP CSQ or SnpEff ANN) or a MAF. VCF read counts from FORMAT `AD`
and `DP` of the tumor column, else `AF` (a fraction; a value above 1 is refused as possibly
percent); the tumor column is the only sample, else the `tumor_sample` option, else
`##tumor_sample=`; two samples and none named are refused. Strelka tier counts and
multi-allelic records are not read (said in a note). MAF: `t_depth`, else `t_ref_count +
t_alt_count`; a MAF's FILTER column is read by the VCF rule (PASS or "."), and without one
`counts.filtered` is false. Writes `counts` and `genome_build` (GRCh37 or GRCh38 by the names a
`##reference=` path or `NCBI_Build` holds; any other value is not stored, with a note; "v37"
alone names no build, since GENCODE v37 is a GRCh38 release, and only "g1k_v37" is GRCh37). A
VCF's AF is read with its dot as a decimal point. Options: sample type, site, territory (Mb), tumor sample. A plasma sample opens
the ctDNA workbench. An empty panel is read as not stated: every gene is kept and the panel is
written as null.

`copy_number`: IGV/DNAcopy SEG and GDC segment files (log2 ratios), GDC ASCAT segments (copies),
GDC gene-level copy number (copies), cBioPortal discrete calls (wide or long, -2 to 2). One sample
per import; positions as the file gives them, a `chr` prefix dropped; at most 50,000 segments and
50,000 genes (`model.LIST_CAPS`). Options: date, sample, sample type, purity, ploidy, the method behind them,
and `genes` (keep only these, matched in any case, before the cap is counted; recorded as the test's `panel`). Quoted R
headers are read. A dot is always a decimal point (1.234 is a high copy number); only a cell with a
comma goes through the decimal-comma rule. Several tests of one file are read gene by gene (see
"Copy number across tests"); only the clonal range still needs one test, the copy-number test of
the same sample and date as the variant test. A sample name taken from the file gets a note: check it is not an identifier.

## Left out

AlphaMissense, COSMIC, OncoKB and Cancer Hotspots tables; cohort percentiles (no reference
cohort); MuFFLe++'s 16-gene driver list (no source); gene calls from segments (a log2 ratio needs
purity and ploidy); fusions; plasma calls (the ctDNA workbench); clonal order (evolution).
