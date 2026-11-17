# ctDNA workbench

Circulating tumor DNA across blood draws: each tracked variant's allele fraction against the
assay's detection limit, how it moved on treatment (molecular response), variants seen for the
first time, and which may come from blood cells (clonal hematopoiesis). It follows the disease
between scans. It never says to change treatment. Code: `tumorkit/workbench/ctdna.py`, its
thresholds and trial rows in `tumorkit/workbench/ctdna_rules.py`, the page `app/views/ctdna.py`,
the import route `tumorkit/intake/ctdna_csv.py`. Adapted from MuFFLe++ `workbench/ctdna.py` (MIT).

## What it reads

Sequencing entries whose `sample_type` is `plasma`, active and dated. An entry with no sample type
is not plasma (not stated is never read as tissue or as plasma). Allele fractions, detection limits
and tumor fractions are fractions from 0 to 1 in the file; the page shows percent.

| Key | Use |
|---|---|
| `tracked` | what the assay looked for: a tracked variant that is not in `variants` is "not detected" |
| `variants` | what was found, with `vaf`, `alt`, `depth` |
| `panel` | a gene on the panel counts as looked for |
| `detection_limit` | the assay's limit; without one, a placeholder of 0.1% |
| `tumor_fraction` | for molecular response by tumor fraction; 0 means the assay estimated none |

"Not detected" is said only where the sample covered the variant: it is tracked, found, or its
gene is on the panel. A sample that lists what it looked for, and not this variant, says "not on
the assay"; a sample that states nothing (a plasma VCF with no `tracked` and no panel) says
"coverage not stated". Neither counts toward clearance or a first appearance.

## Calls (rules on observed values; thresholds are placeholders)

Each covered draw gets one call: detected (at the first covered draw), new (detected after covered
draws below the limit), rising (at least 2x the previous detected value), falling (at most 0.5x),
stable, not detected, cleared (below the limit at 2 consecutive covered draws after detection). A
value exactly at the limit counts as detected. A variant reported below the sample's own limit is
"not detected", with the reported value in the rule. The rising, falling, cleared and flat ratios
have no published source: they are placeholders, and the page and the Methods page say so.

## Molecular response (ctDNA), not RECIST

`ctdna.response` is the change in circulating tumor DNA between a baseline draw and a later one,
not the RECIST response of the Response workbench. For each later draw the baseline is the last
draw on or before the start of the latest treatment given that day (no draw before it: no row);
with no treatment that day, the first draw. Two metrics: the maximum allele fraction of the
tumor-picture variants covered at both draws, and the tumor fraction when both draws state one.
The three published cut-offs are shown side by side: MR50 (a fall of at least 50%), MR90 (at least
90%) and MR100 (clearance: nothing detected at the later draw; not applicable to tumor fraction,
where 0 means none estimated). There is no consensus definition: Friends of Cancer Research
ctMoniTR; Vega DM et al., JCO Precis Oncol 2022;6:e2100372, doi 10.1200/PO.21.00372 (pooled
advanced non-small-cell lung cancer on immune checkpoint inhibitors). The kit validates none of
them for any cancer.

## Origin

A plasma variant found in the tumor's sequencing (tissue, or a sample whose type is not stated) is
tumor-matched. One not found there, in DNMT3A, TET2 or ASXL1 (`tumorkit.genesets.CH_GENES`;
Jaiswal 2014, Razavi 2019), is possible clonal hematopoiesis and is kept out of the tumor picture
(molecular response and alerts leave it out). Any other is kept, origin unconfirmed. The list is
not exhaustive: only matched white-cell sequencing settles where a variant comes from.

## Trial triggers (a hypothesis for clinician review)

`ctdna_rules.TRIGGERS` holds, by cancer, what a published trial studied when a variant appeared in
plasma. Breast: a new or rising ESR1 mutation while on an aromatase inhibitor (PADA-1, SERENA-6;
Schiavon 2015 on the adjuvant setting). Each match is set beside what the record shows (treatment
that day, its stated intent, progression, how often plasma was drawn, the next treatment) and is
labeled a hypothesis. Another cancer has no rows, so no trigger. Nothing here says to change
treatment.

## Also

`low_shedding` lists draws where no tumor-matched variant was detected (a "not detected" there may
be low shedding). `lead_lag` sets each new or rising call against the next stated progression
(an imaging read, or a progression or recurrence event) and the next value of the cancer's tumor
marker above its limit (`ctdna_rules.MARKERS`, breast: CA 15-3), in days: an observed order, not a
lead time.

## Keys

Findings: `ctdna:<gene>:<change>` (the latest covered call), `ctdna:ch:<gene>:<change>`,
`ctdna:shedding:<date>`, `ctdna:mr:<metric>:<date>`, `ctdna:trigger:<gene>:<change>:<date>`.
Alerts, on the latest draw only: `ctdna:<gene>:<change>:<call>` (new or rising, observed, weak)
and `ctdna:trigger:<gene>` (a hypothesis, when the trial's situation applies).

## The CSV route

`ctdna_csv`: one row per tracked variant per draw; each date becomes one plasma entry
(`docs/adding-a-route.md` style). Columns `date`/`day`/`month`, `gene`, `change`, `vaf` (a
fraction) or a percent column (`vaf_percent`, `vaf %`, `vaf pct`), and optionally `alt`, `depth`,
`detected`, `detection_limit`, `assay`, `tumor_fraction`. A change is stored in the contract's form
(`H1047R` and `p.His1047Arg` become `p.H1047R`; a `c.` change is kept); one that cannot be brought
to it is refused. A value above 1 in a fraction column is refused with the hint to name the column
in percent; `<0.1%` is not detected below 0.001. A row is refused for two limits, tumor fractions or
assays on one date, `alt` above `depth`, a percent and a fraction that disagree, or a `detected`
that the value contradicts. At most 5,000 rows. Options: `assay`, `detection_limit` (the default
for rows without one) and `sample`. Importing the same file twice with a different default limit
gives two entries per date (`ingest` compares whole details).

## What it cannot see

Where the disease is; a tumor that sheds little DNA; a blood-cell variant without matched
white-cell sequencing; anything the assay did not look for; tumor size; and what to give.

The example (`tumorkit/examples/breast/ctdna_1.csv`) is synthetic, written by hand.
