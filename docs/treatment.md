# The treatment workbench

What the treatment workbench computes from a patient file and where its rules come from. Code:
`tumorkit/workbench/treatment.py`. Page: `app/views/treatment.py`. It describes what the record
holds: the lines of therapy, how long each ran, what ended it, and a swimmer lane of the
patient's course. It never says what to give next.

## What it reads

Treatment entries (`kind="treatment"`): `name` (a drug or a regimen), `date` (start),
`end_date` (stop; none means ongoing), and from `details`: `drugs` (a list of names), `line`
(a whole number from 1, as the record states it), `stopped_for` (one of `model.STOP_REASONS`)
and `intent`. Events with a `details.type` (one of `model.EVENT_TYPES`) become marks on the
swimmer. A value of the wrong type is read as not stated, so a hand-edited file does not break
a screen.

## The functions

| Function | Returns |
|---|---|
| `courses(file)` | each active treatment entry: name, drugs (from `details.drugs`, else the name split on `+`, `/` and `,`; lower case, each once), start, end or "ongoing", intent, the stated line, why it stopped, the entry id |
| `lines(file)` | the lines in order of their start: number, label, drugs, start, end or "ongoing", the courses in it, how it was decided, its evidence label, the reasons for each placement, and a note when only some courses state a line |
| `durations(file)` | per line: days on treatment, days to the next line's start (or "open"), and why a course was left out of the arithmetic |
| `swimmer(file)` | `bars` (the dated lines) and `marks` (typed events, response time points, raised marker alerts), each with date, day, label and entry ids |
| `rule_for(cancer)` | the `LineRule` applied to a file of that cancer |

## How a line is decided

- **Stated in the record** (observed): every course with `details.line` keeps its number.
  Courses that state the same number are one line.
- **Reconstructed by a rule** (model inference): a course without a stated line is compared with
  the line running at its start. It belongs to that line when it starts within the rule's
  window after the line's start, or when it adds no new drug and the gap since the line's last
  end is no longer than the rule's gap (an overlap is a gap of 0, so dropping a drug is not a
  new line). Otherwise it starts a new line, and the reason is kept.
- **Mixed**: when only some courses state a line, the stated lines are kept and the others are
  placed by the rule; each line's `note` says so. A course placed into a stated line makes that
  line a model inference. A reconstructed line takes the next free number after the line before
  it; when the record already uses that number, it stays unnumbered ("Unnumbered line (e0004)")
  rather than renumber the record.
- A course with no start date and no stated line cannot be placed: `durations` lists it with the
  reason. A stated course with no start date stays in its line and is left out of the
  arithmetic.

## The rules (`RULES`)

| Rule | Window | Gap | Cancers | Source |
|---|---|---|---|---|
| Meng 2021, NSCLC | 28 days | 180 days | `non-small cell lung cancer`, `non-small cell lung`, `nsclc` (hyphens and case ignored) | Meng W et al. JMIR Med Inform 2021;9(10):e29017, doi:10.2196/29017, the refined algorithm; read in full text (PMC8548977) on 2026-11-16 |
| default rule (placeholder) | 28 days | 120 days | every other cancer | placeholder, not validated for any cancer |

What the Meng rule leaves out here: the paper's substitutions (cisplatin and carboplatin,
paclitaxel and albumin-bound paclitaxel), continuation and switch maintenance drugs, and the gap
exceptions for tyrosine kinase inhibitors. The rule's source says so, and every reconstructed
line carries an `uncertainty_note`.

Checked and not shipped: Grady CB et al., Pharmacoepidemiol Drug Saf 2024;33(12):e70049,
doi:10.1002/pds.70049 (metastatic NSCLC; read in full text, PMC11588435, on 2026-11-16): a
28-day window, a 90-day window for angiogenesis inhibitors, and a 60-day gap. It is verified, but
one cancer gets one rule, and its gap disagrees with Meng's 180 days. A project that prefers it
adds `LineRule("Grady 2024, NSCLC", 28, 60, (...), Source(LITERATURE, ...))` before the Meng row
(the first rule that covers a cancer wins). The research note's other sources (a 90-day gap,
Innovations in Pharmacy 2025; a 45-day example, PharmaSUG 2024) were not read and are left out.

## Durations

Time on treatment runs from a line's start to its end. An ongoing line is measured to the
file's last dated entry (any start or end) and marked ongoing. Time to next treatment runs from
a line's start to the next line's start; the last line's is open. These are plain arithmetic on
the recorded dates; censoring and death belong to the outcomes module.

## The swimmer

One bar per dated line, coloured by its drugs; an ongoing bar ends at the file's last dated
entry with a triangle. Marks sit on the line running at their date ("Off treatment" otherwise):

- events whose `details.type` is one of `EVENT_TYPES`;
- the response workbench's time points (its findings keyed `response:<date>`, with the response
  course when it is past the first), when that workbench is registered;
- the labs workbench's raised rise alerts (keys `labs:<analyte>:rise:<rule>`), when registered.

Other workbenches are read inside `swimmer` through `workbench.load_all()` and the registry, and
skipped when absent.

## Findings

| Key | Label | What |
|---|---|---|
| `treatment:line:<n>` | observed when stated, model inference when a rule placed any course | the line, its drugs, dates and why it stopped; `detail.value` is the days on treatment |
| `treatment:line:unnumbered:<entry id>` | model inference | a reconstructed line the record's numbers leave no room for |
| `treatment:current` | as the line | the latest ongoing line, else the latest to end |

No alerts. `methods()` lists the stated-line rule, each `LineRule` with its source and cancers,
and the duration arithmetic.

## Left out

Dose intensity (no dose data in the contract yet), licensed regimen vocabularies (ATC, HemOnc),
the Meng exceptions above, line 0.5, and any wording that suggests a next treatment.
