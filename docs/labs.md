# The labs workbench

What the labs workbench computes from a patient file, where each threshold comes from, and what
it leaves out. Code: `tumorkit/workbench/labs.py` (findings, alerts, the rise rules),
`labs_kinetics.py` (how a value moves), `labs_grades.py` (CTCAE grades, eGFR). Page:
`app/views/labs.py`. Adapted from MuFFLe++ (`src/muffle/workbench/labs.py`,
`labs_reference.py`), generalized to any cancer; the CTCAE thresholds were read again from NCI.

Nothing here recommends a treatment, a test or a dose. Every number is shown with its label
(observed, model inference) and its source, for clinician review.

## What it finds

| Finding key | Label | What |
|---|---|---|
| `labs:<analyte>:latest` | observed | the latest value against its reference interval (the lab report's, else the kit's reference table) |
| `labs:<analyte>:rise:<rule>` | observed | a rise a rule with a published source finds, for the cancers that source covers (today only EGTM, breast) |
| `labs:<analyte>:kinetics` | model inference | the log-linear fit of the analyte's dated values in one unit; `detail` holds the slope, its 95% interval (`uncertainty` is half its width), the doubling time or half-life and its interval |
| `labs:<analyte>:grade:<entry id>` | observed | a value in a CTCAE v5.0 grade band, one finding per graded value |
| `labs:Creatinine:egfr` | model inference | eGFR from the latest dated creatinine (2021 CKD-EPI); `uncertainty` is 30 percent of the value (see below) |

Alerts: the rise rules (unchanged), and a CTCAE grade of 3 or higher (consequence 2, trust
strong, threshold the CTCAE row). The kinetics raise no alert: a rise, fall or doubling-time
alert needs a rule with a published source for the file's cancer, and none is shipped beyond
the EGTM breast rule.

`labs.rises(file)` lists each rise a rule finds (analyte, rule, the two points, the percent), for
other workbenches that need the rises without reading alert keys.

## Kinetics (`labs_kinetics`)

- `series(file, analyte)`: the dated values in date order, in one unit. A change of unit starts
  the series again: the run of the latest value's unit is kept, and every point's `split` says
  how many earlier values in which unit were left out.
- `summary(points)`: first, latest, change, nadir and peak with dates, percent from the nadir,
  and with at least 3 dated values over at least 14 days a least-squares fit of the natural log
  of the value against days. The 95% interval of the slope uses Student's t with n - 2 degrees
  of freedom. The doubling time (or half-life) is ln 2 / |slope|; its interval comes from the
  slope's, and has no upper bound when the slope's interval reaches zero. Values of zero or
  below are left out of the fit, and points without a date or a finite value are refused; the
  result says both.
- `windows(file)`: per dated treatment entry, its start and end (or "ongoing"), and per analyte
  the baseline, the nadir on treatment (after the start, up to the end) and the first value
  after the end.
- `baseline_band(points, before)`: the patient's own range before a date (the page uses the
  first treatment's start): median, lowest and highest of at least 3 values.
- `moves_together(file, a, b)`: with at least 4 shared dates (values at most 3 days apart), the
  Spearman rank correlation and which analyte leads: the one whose values correlate more
  strongly with the other's next value than the two do at the same date.

Placeholders (each says so where it is shown): 3 values over 14 days for a fit; 30 days for a
baseline; 3 values for the own range; 3 days and 4 shared dates for moving together, and the
lead rule. A fit describes the values it was given; it predicts nothing.

## CTCAE grades (`labs_grades`)

`GRADES` is keyed by version (`GRADES["5.0"][analyte]`) so a later version can sit beside it;
`grade(..., version="5.0")` and every result, rule text and source name the version. A version
6.0 was published in 2025; it is not implemented here, and its grades were not checked.

Every threshold was read from NCI's published *Common Terminology Criteria for Adverse Events
(CTCAE) Version 5.0*, published November 27, 2017 (U.S. Department of Health and Human Services,
NIH, NCI; the PDF at dctd.cancer.gov, CTEP's "ctcae-v5-8x11.pdf"), on 2026-11-16:

| Analyte (kit name) | CTCAE term | Page | Grades 1 / 2 / 3 / 4 |
|---|---|---|---|
| Hemoglobin | Anemia | 3 | <LLN-10.0 / <10.0-8.0 / <8.0 g/dL; grade 4 is clinical |
| Neutrophils (absolute) | Neutrophil count decreased | 82 | <LLN-1.5 / <1.5-1.0 / <1.0-0.5 / <0.5 x10^9/L |
| Platelets | Platelet count decreased | 82 | <LLN-75.0 / <75.0-50.0 / <50.0-25.0 / <25.0 x10^9/L |
| White cells | White blood cell decreased | 83 | <LLN-3.0 / <3.0-2.0 / <2.0-1.0 / <1.0 x10^9/L |
| ALT, AST | Alanine / Aspartate aminotransferase increased | 78 | baseline normal: >ULN-3.0 / >3.0-5.0 / >5.0-20.0 / >20.0 x ULN; abnormal: 1.5-3.0 / >3.0-5.0 / >5.0-20.0 / >20.0 x baseline |
| Alkaline phosphatase | Alkaline phosphatase increased | 78 | normal: >ULN-2.5 / >2.5-5.0 / >5.0-20.0 / >20.0 x ULN; abnormal: 2.0-2.5 / >2.5-5.0 / >5.0-20.0 / >20.0 x baseline |
| Bilirubin (total) | Blood bilirubin increased | 78 | normal: >ULN-1.5 / >1.5-3.0 / >3.0-10.0 / >10.0 x ULN; abnormal: >1.0-1.5 / >1.5-3.0 / >3.0-10.0 / >10.0 x baseline |
| Creatinine | Creatinine increased | 80 | >ULN-1.5 x ULN / >1.5-3.0 x baseline or ULN / >3.0 x baseline or >3.0-6.0 x ULN / >6.0 x ULN |

How the kit reads them:

- A value equal to a boundary takes the grade the row's wording gives it ("<1.5" excludes 1.5;
  "1.5 - 3.0 x baseline" includes 1.5). Values equal but for float rounding count as equal.
- The value, limits and baseline are converted to the kit's canonical unit first; a unit the
  reference table does not convert is refused with the reason.
- A low count needs the lower limit for grade 1; grades 2 to 4 are fixed values and need none.
  The increased analytes need the upper limit.
- Baseline: in the workbench, a value dated after a treatment's start is graded against that
  treatment's baseline (from `windows`). For ALT, AST, alkaline phosphatase and bilirubin, an
  abnormal baseline (above the upper limit) switches to the baseline bands; with no baseline the
  value is graded as if the baseline were normal, and the rule says so. For creatinine the
  higher of the two grades counts, as the row's semicolons read.
- A value below the lower limit that the lab's own interval puts above CTCAE's fixed value
  (a neutrophil lower limit of 1.4, say) is graded by the fixed values, as the row reads.

## Kidney function

`labs_grades.egfr(creatinine_mg_dl, age, sex)` is the 2021 CKD-EPI creatinine equation without
race (Inker et al., N Engl J Med 2021, doi:10.1056/NEJMoa2102953):
142 x min(Scr/k, 1)^a x max(Scr/k, 1)^-1.200 x 0.9938^age x 1.012 if female, k 0.7 or 0.9 and
a -0.241 or -0.302 (female, male). Adults only. Its tests are the National Kidney Foundation's
own test values (example IT request accompanying its laboratory guidance, Clin Chem
2022;68:511-20). Uncertainty: in the paper's validation set 85 percent or more of estimates were
within 30 percent of measured GFR, so the finding's `uncertainty` is 30 percent of the value.

The workbench uses the latest dated creatinine in mg/dL and the profile's `sex` (female or male)
and `birth_year`; the age is the value's year minus the birth year (within a year). Without
them, or in a file with relative dates, there is no eGFR and `labs.kidney(file)` says why; the
page shows the reason.

## Left out

Rise or response rules for other cancers (PSA, CA-125 and others come from a sourced
specification in a later wave); CTCAE 6.0; grades for other analytes (calcium, potassium,
sodium and others); dose advice of any kind.
