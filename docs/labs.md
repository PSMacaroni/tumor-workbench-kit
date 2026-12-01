# The labs workbench

What the labs workbench computes from a patient file, where each threshold comes from, and what
it leaves out. Code: `tumorkit/workbench/labs.py` (findings, alerts), `labs_markers.py` (the
marker rules), `labs_kinetics.py` (how a value moves), `labs_grades.py` (CTCAE grades, eGFR). Page:
`app/views/labs.py`. Adapted from MuFFLe++ (`src/muffle/workbench/labs.py`,
`labs_reference.py`), generalized to any cancer; the CTCAE thresholds were read again from NCI.

Nothing here recommends a treatment, a test or a dose. Every number is shown with its label
(observed, model inference) and its source, for clinician review.

## What it finds

| Finding key | Label | What |
|---|---|---|
| `labs:<analyte>:latest` | observed | the latest value against its reference interval (the lab report's, else the kit's reference table) |
| `labs:<analyte>:rise:<rule>` | observed | a rise the EGTM rule finds (breast files only); the key is the 0.1 one |
| `labs:<analyte>:marker:<rule>` | observed | a marker rule met (PCWG3, GCIG, IMWG), or an ELN milestone read; `detail` holds the percent against the reference (the value, for a milestone), the status, the category, the rule, its source and `read_in` |
| `labs:<analyte>:kinetics` | model inference | the log-linear fit of the analyte's dated values in one unit; `detail` holds the slope, its 95% interval (`uncertainty` is half its width), the doubling time or half-life and its interval |
| `labs:<analyte>:grade:<entry id>` | observed | a value in a CTCAE v5.0 grade band, one finding per graded value |
| `labs:Creatinine:egfr` | model inference | eGFR from the latest dated creatinine (2021 CKD-EPI); `uncertainty` is 30 percent of the value (see below) |

Alerts: the EGTM rise (unchanged); a marker rule met in the latest line of therapy
(consequence 2; trust strong only when a second value confirmed it as the criteria ask,
moderate for one value, whether its confirmation is still to come or the criteria state none,
and `why_trust` says which); an ELN milestone in warning or failure (meeting a milestone is the
favourable case, so the alert comes when it is not met: strong for a confirmed 3-month failure,
moderate for one value); and a CTCAE grade of 3 or higher on the latest value of an
analyte (consequence 2, trust strong, threshold the CTCAE row); earlier graded values stay
findings. Alerting at grade 3 is the kit's choice, not CTCAE's: it rests on CTCAE's description
of grade 3 as severe or medically significant (introduction, page 2). The kinetics raise no
alert: a rise, fall or doubling-time alert needs a marker rule with a published source for the
file's cancer.

`labs.rises(file)` lists each rise the EGTM rule finds (analyte, rule, the two points, the
percent), as in 0.1, for other workbenches that need the rises without reading alert keys.
`labs.RiseRule`, `labs.RULES` and `labs.rise_rules_for` stay: `RULES` is now a thin view of
the marker rules whose reference is the previous value (only EGTM).

## Marker rules (`labs_markers`)

One general rule, `MarkerRule`, states each criterion as data: the reference a value is
compared with (the previous value, the nadir, the baseline, the upper limit of the interval),
a percent, a multiple or an absolute amount with its unit, a time after the start of treatment
before which a value does not count, a confirmation (a later value at least so many days
later, at most so many, that still meets the rule, every value on the way meeting it too), and
the course it applies to (after a fall below the baseline, with none, a baseline raised or not).
A rule applies only to files whose cancer is one its source covers (`rules_for(cancer)`, names
compared without case, brackets, hyphens or extra spaces, so "Prostate cancer (castration
resistant)" is a castration-resistant prostate file); a
file of another cancer gets none, and the page says why.

`assess(file)` gives, for each rule of the file's cancer, each of its markers with a dated
value and each line of therapy that holds values, a status with the reason: "met and
confirmed" (a second value confirmed it as the criteria ask), "met, not confirmed" (one value,
the confirmation still to come), "met" (one value, and the criteria state no confirmation),
"not met" or "cannot be assessed". It also gives the reference value with its date and why it
is the reference, the values compared with their entry ids, the date the rule gives the event
(the first value that meets it), the line's start, and the lowest value in the line against the
baseline. Every text says "by the marker rule" and names the criteria: a marker rule is not a
radiological finding, and nothing says the disease progressed or responded, or what to do.

How the kit reads every rule:

- Values are taken in the rule's unit, converted as intake converts them
  (`labs_reference.canonical`); a value in a unit the table does not convert makes the rule
  "cannot be assessed" and says which. A lab entry whose value is not a finite number or whose
  date is not an ISO date is left out of every series (`labs.left_out(file)` lists it with the
  reason, and a rule's reason says how many of its marker were left out); a limit that is not a
  finite number is never compared.
- Rules count from the starts of the lines of therapy, as the treatment workbench reconstructs
  them (`labs_kinetics.line_starts`, from `treatment.lines`: a course of drugs given alongside
  never starts a line). Each line is a window of its own, up to the next line's start. Findings
  come for every line that holds values; the latest line keeps the plain key and an earlier one
  adds its start date (`labs:<analyte>:marker:<rule>:<start>`); alerts come only for the latest
  line. With no dated line, a rule cannot be assessed and says why (a placeholder reading,
  `START_SOURCE`). The newest line is the latest window from its start, even before it has a
  value, so an earlier line's event moves to its dated key and raises no alert once a new line
  begins. A pretreatment value may come from long before the start (across an earlier line
  with no value): each row gives its date and age in days.
- The treatment windows (`labs_kinetics.windows`) open at each treatment entry's start, drugs
  given alongside included, and give the CTCAE grade baselines, since such a drug can cause the
  change graded (zoledronic acid and creatinine); the marker rules count from the lines of
  therapy instead. The page says both, and its Treatment windows table names the line running
  when a window's start is not a line's start. The kinetics fit is not cut at any start.
- The baseline is the last value on or before the line's start; only GCIG's response row asks
  for it within 14 days. The nadir is the lowest value from the baseline up to the value
  compared (the earliest of equal values).
- A condition on the course (after a decline, no decline, raised then normal, raised and never
  normal) is judged on the values before each value compared, and the first event met is
  reported: a later value never unsays it.
- Values equal but for float rounding count as equal, so a boundary value meets the rule.

| Rule | Cancers | Reference and threshold | Confirmation | Read in |
|---|---|---|---|---|
| EGTM breast | breast | a rise of 25 percent or more over the previous value, the new value above its interval (the latest two values, as in 0.1) | EGTM asks for a second specimen within a month: never seen, so always "met, not confirmed" | primary: Molina et al., Tumour Biol 2005;26:281-293 (the LMU Munich repository copy) |
| PCWG3 PSA after decline | prostate (PCWG3 is the criteria of trials in castration-resistant disease; the rule text says the record does not say whether the disease is, except for a file whose cancer is named castration-resistant prostate cancer, crpc, mcrpc or nmcrpc) | at least 25 percent and 2 ng/mL above the nadir, for a value after a value below the baseline | a value at least 21 days later that still meets it; dated at the first value | primary: the text of Scher et al. 2016 on PMC (PMC4872347), Tables 3 and 5 and the PSA doubling time paragraph, read through a text fetch of the page |
| PCWG3 PSA no decline | as above | at least 25 percent and 2 ng/mL above the baseline, after 12 weeks (more than 84 days); for a value with no value below the baseline before it | the row states none: "met" | as above |
| GCIG CA-125 response | ovarian, fallopian tube, primary peritoneal | at least 50 percent below a baseline at least twice the upper limit, taken at most 14 days before the start | a value at least 28 days later that still meets it, each value on the way at most 10 percent above the one before (variation within the interval does not count); dated at the first value | secondary: the GCIG appendix of a ClinicalTrials.gov protocol (NCT05041257) |
| GCIG CA-125 A / B / C | as above | the baseline is the last value before the start, however early. A, baseline raised and a value within the interval since: twice the upper limit; B, raised and no value within it since: twice the nadir; C, normal before treatment: twice the upper limit | a value at least 7 days later that still meets it; dated at the first value | secondary, as above |
| IMWG M-protein | myeloma | IMWG 2016: at least 25 percent and 0.5 g/dL above the nadir, or a rise of at least 1 g/dL when the nadir was 5 g/dL or more. The kit's reading: IMWG measures from the lowest confirmed response value, the kit from the lowest value, confirmed or not; and the 1 g/dL clause, listed under the 25 percent lead-in, is read as a path of its own | the next assessment also meets it (two consecutive assessments) | secondary: the International Myeloma Foundation's page (its table is the 2006 one), and the 2016 wording as the kit's lead quotes Kumar et al. 2016; the 2016 paper not read |
| ELN 3 / 6 / 12 months | chronic myeloid leukaemia | the BCR-ABL1 value (International Scale) nearest day 91, 182 or 365 after the line's start, within 30 days: 3 months optimal at most 10 percent, else warning; 6 months optimal at most 1, warning up to 10, failure above; 12 months optimal at most 0.1, warning up to 1, failure above | at 3 months, above 10 percent is failure when a value 30 to 91 days later is also above 10; otherwise the criteria state none | primary: Hochhaus et al. 2020, Table 4 (Europe PMC full text) |

For a milestone the status is "met" when the value is optimal and "not met" otherwise, with the
category (optimal, warning, failure) beside it. Which value is "the 3-month value", and reading
ELN's "confirmed within 1-3 months" as a value 30 to 91 days later with every value on the way
also above 10 percent (so 12, then 11 fourteen days later, then 9 is a warning), are the kit's
choices (`ELN_SAMPLE`, a placeholder).

PSA doubling time inputs (`doubling_inputs(file)`, prostate files): the latest consecutive PSA
values of at least 0.2 ng/mL whose first and last are at most 365 days apart; PCWG3 asks for at
least 3 over at least 8 weeks. When they meet it, the page shows the doubling time from the
kinetics' log-linear fit of those values (model inference). The paper prints the minimum as
"0.2 ng/dL"; the kit reads ng/mL, the unit of every other PSA number in the paper. PCWG3 also
asks for the most recent values during androgen deprivation therapy, which the kit does not
check.

What the rules do not check, and say so in `asks`: GCIG's exclusions (samples after mouse
antibodies, or within 28 days of medical or surgical interference with the peritoneum or
pleura); IMWG's urine, free light chain, marrow, imaging and calcium criteria. For myeloma the
page reports the lowest serum M-protein on treatment against the baseline; a response category
(PR, VGPR, CR) also needs urine and immunofixation results and is not given. KELIM, the CA-125
elimination rate, is the output of a population model and is not computed: its published
calculator is at <https://www.biomarker-kinetics.org/>.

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
  Spearman rank correlation with its n, and the two rank correlations one shared date apart with
  theirs (`lagged_n`). A leader is named only with at least 8 lagged pairs (fewer give a
  correlation of plus or minus 1 too often by chance): the analyte whose values correlate more
  strongly with the other's next value than the two do at the same date, with the median gap in
  days between shared dates. Below 8 the text says there are too few shared dates to say.

Placeholders (each says so where it is shown): 3 values over 14 days for a fit; 30 days for a
baseline (a value 30 days before the start counts, 31 does not); 3 values for the own range; 3
days and 4 shared dates for moving together, 8 lagged pairs and the lead rule. A fit describes
the values it was given; it predicts nothing. A change under half a percent per 30 days is shown
as level, and a time over 100 years as "more than 100 years".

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
- Limits: an interval from the lab report is used as it is. An interval from the kit's reference
  table, for an analyte whose table interval differs by sex, is taken for the profile's sex;
  with no sex of female or male it stays the wider of both, and the rule text says the grade may
  be lower than with the patient's own limits. A value left ungraded that way says so in its
  reason, and the page's grade table lists it as "no grade". A sex-specific interval is named in
  the rule ("the reference table's female interval"), since the value's Reference column shows
  the wider one. A treatment's end date that is not an ISO date counts as not recorded.
- Baseline: in the workbench, a value is graded against a treatment's baseline only inside that
  treatment's window: the latest treatment that started before the value, up to its end (an
  ongoing one until the next starts). A value on the start day is the baseline itself; a value
  before any treatment, after the latest one ended, or under a treatment with no baseline is
  graded without one. For ALT, AST, alkaline phosphatase and bilirubin, an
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

The workbench uses the latest dated creatinine (converted to mg/dL as intake converts it, so a
hand-edited "mg/dl" or "umol/L" works) and the profile's `sex` (female or male)
and `birth_year`; the age is the value's year minus the birth year (within a year). Without
them, or in a file with relative dates, there is no eGFR and `labs.kidney(file)` says why; the
page shows the reason.

## Left out

Marker rules for other cancers and criteria: IGCCCG risk groups (they need sites, not only
markers), calcitonin, CEA and thyroglobulin doubling-time rows (not verified on a primary
source), IMWG response categories, ELN's "any time" row and the EGTM fall rule (a confirmed fall
of more than 50 percent: breast findings stay as in 0.1), PCWG3's PSA response (a percent change
reported at 12 weeks, no threshold); CTCAE 6.0; grades for other analytes (calcium, potassium,
sodium and others); dose advice of any kind.
