# Response assessment (RECIST 1.1)

`tumorkit/workbench/response.py` does the arithmetic a trialist does by hand on the lesion
measurements recorded at each scan: the target sum, the baseline and the nadir, the percent
changes, the response at each time point and the best overall response, by the published rules
of RECIST 1.1 (Eisenhauer EA et al., "New response evaluation criteria in solid tumours: revised
RECIST guideline (version 1.1)", Eur J Cancer 2009;45:228-247, doi:10.1016/j.ejca.2008.10.026).
Every result is **computed from recorded measurements, not a radiologist's read**, and the
engine never chooses the target lesions: it takes the roles as recorded and reports, in
`checks`, where they depart from what the criteria ask.

The rules are written as code with the paper's section numbers in comments and in the texts the
engine returns. The paper's tables and sentences are not copied here; read the paper.

## Input

An imaging entry's `details.lesions`, a list of `{id, site, role, node, mm, state}`
(`tumorkit/model.py`). A lesion keeps its `id` from scan to scan. `role` is `target`,
`non-target` or `new`. `mm` is the longest diameter, or the short axis when `node` is true.
Imaging entries of the same date are one assessment.

`state` is one of six words (`response.STATES`), by role (`response.ROLE_STATES`), in any
case:

| State | Target | Non-target | New |
|---|---|---|---|
| `measured` | its `mm` (needed) | | |
| `too small` | present but too small to measure: 5 mm (4.3.2), or `mm` when given | | |
| `absent` | gone: 0 mm | gone | not counted |
| `not evaluable` | not assessed | not assessed | not counted |
| `present` | | persists | a new lesion |
| `unequivocal progression` | | progression (4.3.3) | |

No state reads as `measured` for a target and `present` otherwise. Any other word, a word its
role does not take, or a state that is not text, makes that lesion not evaluable, and `checks`
lists it.

How a course's baseline disease is read, and when a lesion counts as new, is a kit choice (below).

The `lesions_csv` route writes these entries from a CSV with one row per lesion per scan:
`date` (or `day` / `month` in a relative file), `lesion`, `role`, and optionally `site`, `node`
(yes / no), `mm`, `state`, `modality`. A row is refused, with its reason, for a repeated lesion
id on one date, a negative or non-finite size, an unknown role or node value, a state that is
not one of the six words or not one its role takes, a target with neither a size nor a state
that stands for one, and an absent lesion given a size. It writes the state word into the entry,
so a blank state is stored as `measured` (a target with a size) or `present`.

## Courses: one per line of treatment

Response is assessed per course, one course per line of treatment, the way trials assess each
line against its own baseline. The criteria paper defines the arithmetic within one line; how a
record of several lines is split into courses is the kit's rule:

- course 1's baseline is the last scan on or before the first treatment's start, else the first
  scan;
- a new course begins at a treatment that starts after the course in progress reached
  progressive disease, or whose `details.line` is greater than that course's line (when both
  are stated). Its baseline is the last scan on or before that treatment's start (the scan
  that showed progression can be both the last time point of one course and the baseline of
  the next), and its nadir starts again from there.

Without this, scans on a second line that hold steady near the level at which the first line
progressed would be read as progression again against the first line's nadir.

## What it computes

- `assessments(file)`: the dated scans with lesions, in order.
- `timepoints(file, baseline=None)`: every course's time points in order, each with its
  `course` number and line, the baseline used and how it was chosen (`baseline_basis`), the
  target sum, the baseline sum, the nadir (the smallest complete sum before this scan in the
  course, its baseline included) and its date, the changes from both, the target, non-target
  and overall responses and the rule that decided. `baseline` takes the entry id of another
  scan for course 1.
- `courses(file)`: each course's number, line, baseline and start.
- `best_overall(file, confirm=True, min_stable_days=42, course=1)`: the best overall response of
  one course with (`confirmed`) and without (`unconfirmed`) confirmation; `response` is the one
  `confirm` picks. One dict per call; ask for each course by number.
- `checks(file)`: the departures from the criteria, at every course's baseline and after it.
- `spider(file)`: percent change from each course's baseline over time, each row with its
  `course`; `waterfall(files, course=1)`: each file's best change and best response in one
  course, the first unless told.

| Rule | Paper | Source kind |
|---|---|---|
| Target response: CR, PR at least 30% below the baseline sum, PD at least 20% and 5 mm above the nadir, else SD | 4.3.1 (p. 232-233) | guideline |
| Nodes keep their short axis; a CR needs every target node under 10 mm | 4.3.2, 4.4.4 | guideline |
| Too small to measure: 5 mm; gone: 0 mm; a size given wins | 4.3.2 (p. 233) | guideline |
| A missing target makes the time point not evaluable, unless the measured ones already prove PD | 4.4.2 (p. 234) | guideline |
| Non-target: CR, non-CR/non-PD, PD; time point by Table 1 or Table 2 | 4.3.3, 4.4.1 (p. 233-235) | guideline |
| Best response without confirmation; stable disease counts only after the protocol's minimum | 4.4.3, 4.6.1 (p. 234, 236) | guideline; the 42-day default is a **placeholder** |
| Best response with confirmation, Table 3; PR, NE, PR counts as confirmed | 4.4.3, 4.4.4 (p. 235) | guideline (28 days, the paper's "generally 4 weeks") |
| Checks: 5 targets, 2 per organ, 10 mm measurable, 15 mm for a target node, nodes under 10 mm not recorded, baseline within 4 weeks of the start | 3.1.1, 3.2.1, 4.2 (p. 230-232) | guideline |
| Not applied to lymphoma | 2 (p. 230) | guideline |

The comparisons are exact (sizes are read as decimals), so 70.0 mm against a 100 mm baseline is a
30% fall and a partial response, and 70.1 mm is not. Percentages are shown to one decimal; to
two when one decimal would show -30.0% or +20.0% for a figure that does not reach it (70.04 mm
shows -29.96%); and unrounded when two decimals would still show the threshold (70.004 mm shows
-29.996%).

`checks` groups target lesions by organ using the site text as recorded: "liver segment 4" and
"liver segment 7" count as two organs, and lymph nodes at different stations are not grouped,
although imaging charters commonly count all lymph nodes as one organ (the 2009 paper does not
say).

## Choices the paper leaves open, and what the kit does

- **Baseline disease of a course** is what its baseline scan records in a state other than
  `absent`. A lesion the baseline lists as `absent`, in any role, is not baseline disease: if a
  later scan of that course records it with unequivocal progression, present, too small, or
  measured above 0, it is a new lesion of that course (PD), and the rule names it ("absent at
  the course's baseline"). This holds for course 1 too, and `checks` lists every lesion recorded
  absent at a baseline. A stated unequivocal progression, or a lesion recorded as `new`, is not
  unsaid by any measurement.
- **The node exception:** a node seen again under 10 mm short axis, or too small to measure, is
  not counted as a new lesion, because the paper treats a node under 10 mm short axis as
  non-pathological (Eisenhauer et al., Eur J Cancer 2009, section 4.2, p. 232).
- **Within a course, a lesion of its baseline disease is never a new lesion of that course.** One
  the baseline records as `new` is baseline disease and is followed as a non-target (it blocks a
  complete response while present, and listing it again is not progression); a baseline target
  or non-target later recorded as `new` keeps its baseline role. `checks` lists both.
- **Stable disease minimum.** The protocol sets it (in general not less than 6 to 8 weeks); the
  default 42 days is a placeholder and says so. It is counted from the start of the course's
  treatment when the baseline is on or before it, else from the baseline scan.
- **Confirmation.** A CR or PR is confirmed by the next time point that is not NE when that one
  meets the criteria at least 28 days later; one that meets them sooner is passed over.
- **CR then PR** (Table 3, note a): read as disease seen after a complete response, so the best
  response is SD when the minimum is met, else PD. The note's other reading (the first CR is
  revised to PR when small lesions were likely still there, best response PR) needs a reader;
  the rule text says so ("PR if the first CR is revised, for review").
- **PR then SD** is SD, as Table 3's row reads: the table attaches no minimum duration to that
  row, and the rule text says it was taken literally.
- **Disease seen after an overall CR** is progression at that point (Table 3, note a): a
  non-nodal target measured above 0, or a non-nodal non-target present again. Only an overall CR
  counts: after a CR of the targets alone (a non-target still present, so PR overall), a target
  seen again goes into the sum and is progression only by the sum rule. Target nodes stay on the
  sum rule, so a normal node's measurement does not overstate progression (4.4.4). A non-target
  node has no sum: after an overall CR, one measured at 10 mm or more, or recorded present with
  no size, is disease again and the time point is PD (a CR needs every node under 10 mm, 4.3.3;
  note a); one under 10 mm stays normal. Every note-a call says "for review".
- **Time points after a course's first progression** do not count towards its best response,
  nor towards its waterfall bar.
- **No scan on or before the first treatment:** course 1's baseline is then a scan after
  treatment began; the basis says so and `checks` lists it.
- **Tumour markers**, which a non-target complete response also needs to be normal, are not read.

## Left out

iRECIST, mRECIST, RANO, Lugano and PERCIST; volumes; reading measurements out of report text;
choosing target lesions; slice thickness (the record does not carry it, so the 10 mm check says
so); dating progression back to the scan where an equivocal new lesion first appeared (4.3.5);
FDG-PET new-lesion rules; duration of response and of stable disease.
