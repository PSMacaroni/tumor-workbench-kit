# Omics

The omics workbench reads a patient's measured molecular layers: RNA expression, protein and
DNA methylation, one `omics` entry per layer and sample (`tumorkit/model.py`). Code:
`tumorkit/workbench/omics.py`, its data `tumorkit/workbench/omics_sets.py`, the route
`tumorkit/intake/omics_table.py`, the page `app/views/omics.py`.

## What it shows, and how each line is labeled

| Part | What | Evidence |
|---|---|---|
| Layers | the latest entry of each layer: scale, features, assay, sample, date, reference cohort | observed |
| Recorded markers | each recorded biomarker of the cancer (breast: ER, PR, HER2) beside its gene's RNA (ESR1, PGR, ERBB2) and its antibody on a protein array | observed; model inference when a high or low call is made |
| Promoter methylation | gene-level beta of the cancer's named genes (breast: ESR1, BRCA1, RASSF1, GSTP1, CDKN2A, each with its paper), methylated or not, its RNA beside it | observed; hypothesis when it reads "consistent with silencing" |
| Cytolytic activity | the geometric mean of GZMA and PRF1 in TPM (Rooney et al. 2015) | model inference |
| Gene sets | scores of the sets a project supplies | observed (plain arithmetic on measured values) |
| Subtype | the nearest of the centroids a project supplies (Spearman, the method of Parker et al. 2009) | model inference, with its margin |
| Search | every line, and a gene or antibody by its whole name | as each line |

Alerts: none. Every call here rests on a placeholder cutoff, and no alert rests on a
placeholder: a marker that disagrees with its gene's level, or a borderline subtype, is a line
for clinician review with its cutoff named as a placeholder.

Silence is not the answer either. `review(file)` returns those lines (each marker line that
disagrees, then each borderline subtype call). The page lists them right under the title, headed
"For clinician review (placeholder cutoffs, so no alert is raised)", each with its evidence
chip. Above them it says "No alert is raised here: the cutoffs behind these lines are
placeholders. The lines for clinician review are listed below." in place of the default words.
With nothing to review the default stays. `findings()` comes in the order a clinician reads:

1. marker lines that disagree;
2. subtype calls, then subtype "no call" findings (a tie, or no correlation above 0);
3. the other marker lines;
4. methylation lines;
5. layer descriptions, set scores and cytolytic activity.

The file's card and `summary()` therefore lead with what needs a look. Each marker line shows the date of
the recorded status (a report's date, or the version that set the profile) beside the date of
the omics sample. Gene symbols are looked up in any case.

## The reference cohort rule

A value is shown as measured. A call made from a patient's value against a reference (high or
low, a subtype, an immune level) needs the cohort the value is relative to, named in the entry's
`reference`. So:

- high or low (a marker; RNA low beside a methylated promoter) is called only on z-scores
  against a stated cohort, at one standard deviation (a placeholder, not calibrated on any
  recorded status: about 16% of any cohort falls below -1 SD);
- a reference stated with values that are not z-scores is recorded and shown, but no cutoff is
  applied against it;
- a subtype is called only on z-scores against a stated cohort (centroids compare
  median-centred values), and only with at least half the centroids' genes or 10 genes, the
  larger (a placeholder); the line says how many centroid genes were measured and which were
  not;
- no subtype is called when the best correlation is 0 or below, or when the top two are equal
  to 3 decimals. This is the kit's own guard, not a published rule. Such a "no call" is a model
  inference finding that says why, and it is not a line for review;
- with no reference cohort, the line says that a percentile or a cutoff cannot be given. The
  kit never invents one, and ships no cohort quantiles.

## Set scores

`set_scores(entry, sets)` takes sets as data: `{name: [genes]}` or `{name: {"genes": [...]}}`.
Sets are scored on tpm, fpkm, log2(tpm+1), log2 and z-scores only (ranks of counts follow gene
length; beta, M-values and "other" say nothing about expression): another scale says "not
scored". On z-scores against a stated cohort a score is the combined z-score of the measured
genes, their sum over the square root of their number (Lee et al. 2008). Otherwise it is the
mean within-sample percentile rank of the
measured genes among all the sample's features (0 to 100, 50 in the middle), a simplified form of
singscore's mean rank (Foroutan et al. 2018): no dispersion term, no rescaling to the
theoretical bounds. Every score says how many of the set's genes were measured.
`signed_scores` takes `{name: {feature: 1 or -1}}` and subtracts a negative member. A member
named twice in different cases counts once; one named with both signs is left out of the score,
and the set's line says so.

## What does not ship

| Left out | Why |
|---|---|
| PAM50 centroids | genefu's table is Artistic-2.0; the registry says fetch, do not copy (lead decision D3). `CENTROIDS` is empty: a project fills it, `{cancer: {scheme: {"centroids": {subtype: {gene: value}}, "source": ...}}}` |
| RPPA pathway members (Akbani et al. 2014) | the article is CC BY-NC-SA 3.0 (D4) |
| ESTIMATE immune and stromal gene lists | the article carries no Creative Commons license (D4) |
| MSigDB Hallmark sets | the registry row is not yet verified on MSigDB's own page, so it is a lead, not a permission |
| cohort percentiles, Youden cutoffs, TCGA-fitted thresholds | they do not transfer from MuFFLe++'s TCGA cohort |
| probe-to-gene mapping (Illumina manifest) | its terms are not checked; the route refuses probe-level files |
| slide immune cells | a later wave |

## The route: `omics_table`

| Input | Layer, scale | Key |
|---|---|---|
| GDC STAR gene counts (`gene_id, gene_name, ..., tpm_unstranded`) | rna, tpm | `gene_name` |
| GDC RPPA (`AGID, lab_id, catalog_number, set_id, peptide_target, protein_expression`) | protein, log2 | `peptide_target`, the array's own antibody name |
| two columns, gene or feature and value | the options `layer` and `scale` (refused without them) | the first column |
| two columns, gene and `beta` | methylation, beta | the gene |

Options: `date` (or `day` in a relative file), `layer`, `scale`, `reference` (the cohort name),
`sample`, `genes` (keep only these). A `genes` value that is not a list is refused. A list that
matches no row is refused ("none of the N genes given is in the table"; "the 1 gene given is not
in the table"), and a member that is not text is named as not a gene symbol. A row that gives only an Ensembl id is refused: the file
does not say the symbol. A second value for a gene keeps the first; in a STAR file the `_PAR_Y`
rows are skipped and other repeated gene names are counted in one note. Two rows whose names
differ only by case are refused (the first spelling is kept). A reference given with values
that are not z-scores is recorded with a note that no cutoff uses it. A non-finite value, a beta
outside 0 to 1 and a negative count, TPM or FPKM are refused by line. A file over 60,000
features, or of probe ids, is refused: aggregate it to one value per gene first. Numbers use a
decimal point; a semicolon-separated file may use a decimal comma.

Examples: `tumorkit/examples/breast/rna_1.tsv` (STAR) and `protein_1.tsv` (RPPA), both written by
hand and labeled synthetic.

## Sources

- Rooney MS et al. Cell 2015;160:48-61. doi:10.1016/j.cell.2014.12.033
- Lee E et al. PLoS Comput Biol 2008;4:e1000217. doi:10.1371/journal.pcbi.1000217
- Foroutan M et al. BMC Bioinformatics 2018;19:404. doi:10.1186/s12859-018-2435-4
- Parker JS et al. J Clin Oncol 2009;27:1160-7. doi:10.1200/JCO.2008.18.1370
- Du P et al. BMC Bioinformatics 2010;11:587. doi:10.1186/1471-2105-11-587 (M-value to beta)
- the five methylation papers in `omics_sets.REFERENCES`, as MuFFLe++ checked them

Adapted from MuFFLe++ `workbench/omics.py` (MIT).
