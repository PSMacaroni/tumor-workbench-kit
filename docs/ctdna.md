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
| `tracked[].depth` | the reads at the variant's position (added by the ctDNA route; the contract allows it) |
| `detection_limit` | the limit the entry states |
| `tumor_fraction` | for molecular response by tumor fraction; 0 means the assay estimated none |

"Not detected" is said only where the sample covered the variant (it is tracked, found, or its
gene is on the panel), states its detection limit, and, when the tracked item gives its depth,
had reads enough: 0 variant reads of that depth whose 95% Wilson upper bound is above the limit
is "not found: too few reads to exclude it (0 of 40)". A sample that lists what it looked for,
and not this variant, says "not on the assay"; one that states nothing (a plasma VCF with no
`tracked` and no panel) says "coverage not stated"; one that looked but states no limit says
"not found (no detection limit stated)". None of these counts toward a first appearance,
clearance, low shedding or MR100.

The kit never turns a call the assay made into "not detected". A call is a variant in `variants`
(a VCF record that passed, a CSV row with detected yes). With no stated limit it is detected, and
the kit's 0.1% placeholder only qualifies it ("reported by the assay at 0.08%; below 0.1%, the
kit's placeholder limit"). Below the sample's stated limit it reads "detected; reported at 0.3%,
below the stated limit of 0.5%": it is detected (no clearance, no MR100, no low shedding), but not
informative, so its value is used for no trend, no molecular response band and no alert; the
chart draws it as an open point. An entry cannot tell an assay's stated limit from one given with
the route's `detection_limit` option at import (the page says "stated in the entry"); the route
says so in a note.

Plasma samples that share a date are never ordered against each other: each is read against the
draws before that date, the latest date's samples are all "the latest" (alerts read every one),
and a draw after two values on one date says "2 samples on <date>" instead of a trend. One
variant gives one alert per date, naming the other sample's reading when it differs; the summary
counts "variant results" across the samples.

## Calls (rules on observed values; thresholds are placeholders)

Each informative draw gets one call: detected (at the first informative draw), new (a first
appearance after informative draws below the limit), re-detected (detected again after one or more
draws below the limit; never alerted as new), rising (at least 2x the previous detected value),
falling (at most 0.5x), stable, not detected, cleared (below the limit at 2 consecutive covered
draws after detection). A value at the limit, also by rounding (0.7% against 0.007), counts as
detected. A variant reported below the sample's stated limit is "detected, below the stated limit"
(above): it ends a run toward clearance and changes nothing else. The next informative detection
keeps its own call: new, re-detected when an informative draw below the limit came before or
after the report or in another sample of the report's date, or rising or falling against the
last informative value. Its rule names every report below the limit made since the last
informative detection ("in between", or "before it" at a first detection). Samples that share a
date are read together and never ordered against each other: an informative detection in any of
them is a detection on that date, and a sample is not called cleared on a date when another
sample of that date reports the variant. The finding counts such draws
apart ("detected in 0 of 0 informative draws; reported below the stated limit in 1 draw"). When a
variant left out of the molecular-response arithmetic was detected at either draw, the change of
the maximum is not computable and no band is met; the row names the variant and what was
reported. The rising, falling, cleared and flat ratios have no published source: they are
placeholders, and the page and the Methods page say so.

## Molecular response (ctDNA), not RECIST

`ctdna.response` is the change in circulating tumor DNA between a pre-treatment draw and a draw
on treatment, not the RECIST response of the Response workbench. For each later draw the
baseline is the last draw on or before the start of the latest treatment given that day (no draw
before it: no row). With no treatment recorded at the later draw, the row is a plain "change
between draws" from the first draw, with no bands: no molecular response is read. Two metrics:
the maximum allele fraction of the tumor-picture variants informative at both draws, and the
tumor fraction when both draws state one. The three published cut-offs are shown side by side:
MR50 (a fall of at least 50%), MR90 (at least 90%) and MR100 (clearance: nothing detected at the
later draw; not computable when a variant was not informative at one draw; not applicable to a
tumor fraction). The row also says which variants moved the other way from the maximum and the
clearance count ("clearance of 1 of 2 covered variants detected at baseline"). A tumor fraction
of 0 at the later draw is "none estimated": no percent, the bands not computable. There is no consensus definition: Friends of Cancer Research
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
plasma. Breast: a new or rising ESR1 mutation while on an aromatase inhibitor (PADA-1, SERENA-6,
both first-line advanced disease on an aromatase inhibitor with a CDK4/6 inhibitor; Schiavon 2015
on the setting of first exposure). A row matches on the drug class and always says what else
matched and what did not. An alert is raised only when the record also shows a CDK4/6 inhibitor
given with the aromatase inhibitor and no stated intent whose text contains "adjuvant", in any
case (so "Adjuvant", "neoadjuvant" and "adjuvant endocrine" exclude it; no intent recorded is not
excluded and says so); otherwise it is a finding. Each
match is set beside what the record shows (treatment that day, its stated intent, progression,
how often plasma was drawn, the next treatment) and is labeled a hypothesis. The trial rows state
the arms each trial randomised to and the progression-free survival it observed. Another cancer
has no rows, so no trigger. Nothing here says to change treatment.

## Also

`low_shedding` lists draws where no tumor-matched variant was detected (a "not detected" there may
be low shedding). `lead_lag` sets each new or rising call against the next stated progression
(an imaging read, or a progression or recurrence event) and the next value of the cancer's tumor
marker above its limit (`ctdna_rules.MARKERS`, breast: CA 15-3), in days. The dates are observed;
setting them side by side is a hypothesis resting on the dates in this one record, not a lead
time.

## Keys

Findings: `ctdna:<gene>:<change>` (the latest call of a draw that looked for it),
`ctdna:ch:<gene>:<change>`, `ctdna:shedding:<entry id>`, `ctdna:mr:<metric>:<entry id>`,
`ctdna:trigger:<gene>:<change>:<entry id>`. Alerts, on the latest draw only:
`ctdna:<gene>:<change>:<call>` (new or rising, observed, weak) and
`ctdna:trigger:<gene>:<change>` (a hypothesis, when the trials' situation applies).

## The CSV route

`ctdna_csv`: one row per tracked variant per draw; each date becomes one plasma entry
(`docs/adding-a-route.md` style). Columns `date`/`day`/`month`, `gene`, `change`, `vaf` (a
fraction) or a percent column (`vaf_percent`, `vaf %`, `vaf pct`), and optionally `alt`, `depth`,
`detected`, `detection_limit`, `assay`, `tumor_fraction`. A change is stored in the contract's form
(`H1047R` and `p.His1047Arg` become `p.H1047R`; a `c.` change is kept); one that cannot be brought
to it is refused. A `vaf` or `detection_limit` column with any value above 1 refuses the file, with
the hint to name the column in percent (every call rests on them); a `tumor_fraction` column with
one is set aside with that reason and the rows are kept. A row with detected yes keeps its value
below the limit too (only "<x" or 0 with yes is refused); a percent value is divided by 100 and rounded (0.7% is 0.007); `<0.1%` is
not detected below 0.001. A row with no `detected` column is read against the date's limit: below
it, the row is tracked, not found. `depth` is kept on the tracked item. A row is refused for two
limits, tumor fractions or assays on one date, `alt` above `depth`, a percent and a fraction that
disagree, or a `detected` that the value contradicts. At most 5,000 rows. Options: `assay`,
`detection_limit` (the default for dates without one; a note says for how many dates it was
used) and `sample`. A limit above 5% gets a note that it may be in percent. Importing the same file twice with a different default limit
gives two entries per date (`ingest` compares whole details).

## What it cannot see

Where the disease is; a tumor that sheds little DNA; a blood-cell variant without matched
white-cell sequencing; anything the assay did not look for; tumor size; and what to give.

The example (`tumorkit/examples/breast/ctdna_1.csv`) is synthetic, written by hand.
