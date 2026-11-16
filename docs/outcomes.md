# Outcomes: endpoints per patient, Kaplan-Meier across patients

Code: `tumorkit/outcomes.py` (standard library only); page: `app/views/outcomes.py`
(`render(file, store)`). Tests: `tests/test_outcomes.py`, `tests/test_app_outcomes.py`.

Everything here describes a set of records. Nothing predicts how any one patient will do, and
nothing is a recommendation. Endpoints are what a record states (**observed**); the curves,
medians, tests and restricted means across files are estimates with their 95% intervals
(**model inference**). Cox regression and competing risks are left for a later wave.

## What the record must say
An event's `details.type` is one of `diagnosis`, `progression`, `recurrence`, `death`,
`last contact` (`model.EVENT_TYPES`). The timeline CSV route reads it from a `type` column; it also
reads a treatment's `drugs` (names separated by `;`), `line` (a whole number from 1) and
`stopped for` (one of `model.STOP_REASONS`). A bad value, or one of these columns filled on a row
of another kind, refuses the row with the reason; a file without these columns reads exactly as
before. A row with more filled cells than the header has columns is refused: in a file split by
semicolons, a drugs cell such as `"drug a;drug b"` must be in quotes. The same holds for a
filled cell under a column with no name (a header that ends with the delimiter); empty padding
cells are fine. A file with no typed events still has endpoints, but nothing in it counts as an event.

## `endpoints(file, *, origin="diagnosis")`
Planned entries and reference material (evidence) are not part of the course and are skipped.

| Part | Rule |
|---|---|
| origin | the earliest dated event of type diagnosis (`origin="diagnosis"`; with two or more, `origin.how` says the earliest was used) or the first treatment's start (`origin="treatment"`); else the earliest dated entry. `origin.how` says which and `origin.fallback` is true for the last case |
| death | the event of type death; one dated before the origin makes the file unusable (a `reason`) |
| progression | the earliest event of type progression or recurrence dated after the origin. One dated on or before a diagnosis origin contradicts the record (`pfs` gets a reason); one on or before a treatment start (or the earliest-entry fallback) came before it, is not counted, and `pfs.how` names it |
| last contact | the latest date an entry records (its date, or a treatment's end date): the last event of type last contact when it is the latest; an entry dated later shows the patient was seen later, and its date is used. Never after the death: entries dated later are counted in `last_contact.how` |

**What the record cannot decide gets a reason, not numbers.** A death event with no date, or
death events giving different dates: `os` and `pfs` are `{reason}`. A progression or recurrence
event with no date, or one dated after the death: `pfs` is `{reason}`. An undated death is never
read as "no death recorded".

Each of `os` and `pfs` is `{days, event, censored_at, entry_ids, how}`:

- **OS**: origin to death from any cause; no death recorded: censored at the last contact, the
  latest date the record shows the patient alive.
- **PFS**: origin to the first of progression, recurrence or death; none recorded: censored at
  the last scan (an imaging entry after the origin, up to the last contact), the last disease
  assessment in the record; with no such scan, at the last contact, and `how` warns that a
  progression may have gone unrecorded.

Source: FDA, Clinical Trial Endpoints for the Approval of Cancer Drugs and Biologics, Guidance
for Industry, December 2018. A file with no dated entry, an unknown `origin` or a death before
the origin returns `{file, reason}` instead.

## Across files

| Function | Returns |
|---|---|
| `kaplan_meier(times, events)` | one row per event time: `time`, `at_risk`, `events`, `censored` and `censored_at` (since the previous row), `survival`, `std_err`, `lower`, `upper` |
| `median(curve)` | `median`, `lower`, `upper`: a time or `"not reached"` |
| `at(curve, t)` | `survival`, `std_err`, `lower`, `upper` at `t`, or a `reason` after the longest follow-up |
| `risk_table(curve, at_times)` | per time: `at_risk` (followed to at least that time) and `events` (up to and including it) |
| `logrank(groups)` | `{name: (times, events)}` in; `statistic`, `df`, `p`, and per group `n`, `observed`, `expected`; or a `reason` |
| `rmst(curve, tau)` | `rmst` and `std_err` up to `tau`, or a `reason` |
| `compare(files, by, *, endpoint="os", landmark_days=None, after_origin=False)` | per group `curve`, `median`, `n`, `events`, `files`, `small`; the `logrank` result; `left_out` with reasons; `notes` and `text` |

### Kaplan-Meier (Kaplan and Meier 1958)
S(t) is the product over event times t_i ≤ t of (1 − d_i / n_i). At a tie, events come before
censorings: a patient censored at an event time is at risk at it. When follow-up runs past the
last event, one more row at the longest follow-up has no events; after the last row, its
`at_risk` minus its `events` are censored at its time (a plot's last ticks).

- Standard error: Greenwood (1926), S(t) × sqrt(Σ d_i / (n_i (n_i − d_i))).
- 95% interval on the log(−log) scale (Kalbfleisch and Prentice 2002):
  S(t)^exp(±1.96 × sqrt(Σ d_i / (n_i (n_i − d_i))) / |log S(t)|). It stays inside 0 to 1. It is
  undefined where S = 0 (`lower`, `upper` and `std_err` are None there) and is 1 to 1 before the
  first event.
- Bad input (a time that is not a finite number of 0 or more, NaN, infinity, a bool, text, or a
  flag that is not true or false) raises ValueError in `kaplan_meier`, the one function here that
  callers feed directly; `logrank`, `rmst`, `at`, `risk_table` and `compare` return a reason.

### Median (Brookmeyer and Crowley 1982)
The first time S(t) ≤ 0.5. Its interval is the set of times whose 95% log(−log) interval holds
0.5: the lower limit is the first time the lower band is at most 0.5, the upper limit the first
time the upper band is (the reading R's `survival` package and `lifelines` use). Either may be
`"not reached"`. Where S is exactly 0.5 over an interval, this gives the interval's start; R
reports the midpoint there.

### Log-rank test (Mantel 1966; Peto and Peto 1972)
At each event time: E_j = d n_j / n; V_jj = d (n_j / n)(1 − n_j / n)(n − d)/(n − 1) and
V_jl = −d n_j n_l (n − d) / (n² (n − 1)). The statistic is (O − E)' V⁻¹ (O − E) over all groups
but the last, with groups − 1 degrees of freedom (for two groups, (O − E)² / V). The p-value is
the chi-square tail, the regularized upper incomplete gamma function Q(df/2, x/2): `math.erfc`
for one degree of freedom, else its series or continued fraction (Press et al., Numerical
Recipes, 3rd ed., 2007); 0 for an infinite statistic, NaN for NaN. A reason instead when there are fewer than two groups, a
group is empty, no one has an event, a group has nobody at risk at any event time, or the input
is refused.

### Restricted mean survival time (Royston and Parmar 2013)
The area under the step curve from 0 to `tau`. Standard error (Klein and Moeschberger 2003):
sqrt(Σ over event times t_i < tau of A_i² d_i / (n_i (n_i − d_i))), A_i the area
from t_i to `tau`. `tau` above 0 and not past the longest follow-up (unless the curve has reached
0). Choose `tau` before looking at the curves; the page does not show a restricted mean for that
reason.

### `compare` and the guard against immortal time
`by` is a profile key (its value as text, a number or yes/no names the group) or a function of a
file. Files are left out, each with its reason, when they have no usable origin, the chosen
endpoint has a reason (above), there is no value for the grouping, or the grouping raises on
them.

**A grouping known only after time zero** (a response, a later treatment) is flagged by the
caller with `after_origin=True`. It must be a function of the file, and it is refused without
`landmark_days`: compared from time zero, one group gets the event-free time it had to survive
to join it (immortal time bias; Suissa 2008). With a landmark L (Anderson, Cain and Gelber
1983): a file whose event or censoring is on or before day L is left out, time starts at L, and
the grouping function is given a copy of the file holding only the entries dated up to day L
(a treatment stopped after L has no end date in it: at L it was still running), so it can only
use what was known then. A profile key flagged `after_origin` is refused even
with a landmark: the profile holds what the file says today and has no date in the patient's
course, so a patient who responded on day 200 would count as a responder at a day-120
landmark. An unflagged profile key with a landmark is allowed, and the result says the profile
is read as it is now.

**Synthetic files are never mixed with public or local files in one curve**: when both are
present the synthetic ones are left out and the result says so. When every file is synthetic,
the result says it describes synthetic data, not patients.

A group under 10 patients is marked `small`, and the page warns that its curve and median say
little. That 10 is a display rule of this kit (`SMALL_GROUP`, a placeholder), not a sourced cut.

## The page
With no file open: a field to group by (cancer, or any profile key holding text, a number or
yes/no), the endpoint (OS or PFS), and a box to flag a field known only after the origin. A
comparison by such a field is not available on the page: its fields hold what each file says
today, not what was known at a landmark, so the box shows why and draws no curves (the
library's `compare` does it with a grouping function and a landmark). Otherwise the curves with
their 95% bands and censoring ticks, the risk table (number at risk with events so far in
brackets), the medians with their intervals, the log-rank
test with observed and expected events, the files left out with their reasons, and the sources.
With a file open: its origin, death, progression and last contact with the entry each comes
from, and its OS and PFS with how each was decided, or a warning naming what the record cannot
decide.

## Checked against
The 6-MP leukemia remission data (Freireich et al. 1963, as listed by Gehan 1965), weeks, the
example most survival textbooks use. Every value below was reproduced by independent
computation: lifelines 0.30.3, run outside the suite, and hand arithmetic.

| Quantity | Value | Reproduced by |
|---|---|---|
| S(t), Greenwood SE, 6-MP arm | 0.857 (0.076) … 0.448 (0.135) | lifelines `KaplanMeierFitter` |
| log(−log) 95% intervals | 6 weeks: 0.620 to 0.952; 23 weeks: 0.188 to 0.680 | lifelines (its exponential Greenwood interval) |
| medians | 6-MP 23 (13 to not reached); placebo 8 (4 to 11) | lifelines `median_survival_times` |
| log-rank | chi-square 16.793, 1 df, p = 0.0000417; observed 9 and 21, expected 19.25 and 10.75 | lifelines `logrank_test` |
| three groups | 24.353, 2 df | lifelines `multivariate_logrank_test` |
| restricted mean to 35 weeks | 23.287 (SE 2.827) | the area by hand and lifelines; the SE by hand with Klein and Moeschberger's formula |
| chi-square tail | 0.05 at the tabled 95th percentiles for 1, 2, 3, 4, 10 df | scipy `chi2.sf`; closed forms for 1, 2 and 4 df |

## Known limits
- PFS does not apply the FDA's further censoring rules: a new anticancer therapy started before
  progression, or two or more missed assessments before the event.
- An imaging read that states progression is not read as a progression event; only typed events
  count.
- One origin per call; `compare` always counts from the diagnosis event (else the earliest dated
  entry) and its notes say how many files fell back.
- No intake route dates an entry with the day of import (the routes take the date the source
  gives, or none), so the last contact is not stretched to an import day; evidence entries carry
  their lookup day in `details.fetched`, have no date and are skipped anyway.
- No Cox regression, competing risks (Aalen-Johansen) or confidence interval for a difference in
  restricted means yet.
