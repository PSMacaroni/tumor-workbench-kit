# The treatment workbench

What the treatment workbench computes from a patient file and where its rules come from. Code:
`tumorkit/workbench/treatment.py`. Page: `app/views/treatment.py`. It describes what the record
holds: the lines of therapy, how long each ran, what ended it, and a swimmer lane of the
patient's course. It never says what to give next.

## What it reads

Treatment entries (`kind="treatment"`): `name` (a drug or a regimen), `date` (start),
`end_date` (stop), and from `details`: `drugs` (a list of names), `line`
(a whole number from 1, as the record states it), `stopped_for` (one of `model.STOP_REASONS`)
and `intent`. Events with a `details.type` (one of `model.EVENT_TYPES`) become marks on the
swimmer. A value of the wrong type is read as not stated, so a hand-edited file does not break
a screen.

No end date means **no stop date recorded**, not that the treatment goes on: the contract says
only that an end date is the stop. Such a line is measured to the file's last dated entry and
every text says so ("N days to <date>, the file's last dated entry; no stop date is recorded, so
the true time on treatment may be shorter or longer"; when a later line starts, "Line 2 began on
<date>; this line's stop is not recorded"). The data keeps a boolean `ongoing` for it.

Where a course's drugs come from (`drugs_from`): `details.drugs` when it names one ("stated").
Otherwise the course name is read by the kit's one reader of drug names, `tumorkit.drugs.read`
(`docs/drugs.md` says how it reads): this workbench keeps no word lists of its own.

- The anticancer agents the reader recognises are the course's drugs. An abbreviation or a
  brand name reads as its generic name ("5-FU" and "Fluorouracil" are one drug, "Herceptin" and
  "Trastuzumab" are one), a biosimilar's suffix belongs to its name ("Trastuzumab-dkst"), and a
  regimen acronym reads as its drugs ("FOLFOX", "R-CHOP x6").
- Doses, units, schedules, cycles, routes, joining words, diluents and a trial arm's label are
  the reader's to drop, so "Paclitaxel 80 mg/m2 weekly" then "Paclitaxel 175 mg/m2 q3w" is one
  drug and one line.
- A drug the reader counts as given alongside (`alongside` in its result: a premedication, a
  corticosteroid, folinic acid, a growth factor) is not a line's drug, however it is named: in
  a course name, inside a regimen acronym, or stated in `details.drugs`. So "FOLFOX" reads as
  fluorouracil and oxaliplatin, "R-CHOP" as four drugs without the prednisone, and a regimen
  written out and then named by its acronym is one line. A course that names only such a drug
  has no drug of its own: it never starts a line and adds no dates to the line it joins (see
  "How a line is decided"), and its reason says which drug it names.
- A name stated in `details.drugs` goes through the same reader, so a stated "Herceptin" and a
  course named "Herceptin" are one drug. A stated name the reader does not know is kept as
  stated. A stated name that names a drug given alongside and no agent is not a drug of the
  course, whatever else it says ("pegfilgrastim on-body injector"). When every stated name is
  such a drug, the course name may still add an agent it names, but never an unread word, so a
  course called "Course 2" that states dexamethasone has no drug. The words left unread are
  kept in the course's `unread` and said wherever the course is shown ("drugx in the course name
  was not read as a drug"): in its line's reasons, also for a line the record states; in its
  row of `durations` when it is in no line; and in a line's text when the line has no drug.
  `drugs_from` then says "partly recognised in the name" when the name also gave an agent, and
  "no drug name read" when it gave none.
- Each part of the name the reader could not read is kept as one more drug name, so a drug the
  list does not hold is not lost.

So `drugs_from` is "recognised in the name" (every part read), "partly recognised in the name"
(something recognised, something kept as written), "split from the name" (nothing recognised;
what is left is the drug name), or "no drug name read". A course with no drug at all
("Radiotherapy", "100 mg") is placed by its dates alone, and its reason says so.

Whenever a rule places a course, the reason says when the drug names of that course, or of a
course already in the line it was compared with, were read from a name and not all are in the
kit's list, and asks to set `details.drugs`.

Two limits of the reading that stay until `details.drugs` states the drugs: two drugs the list
does not hold, written with no separator between them ("Drugx Drugy"), are read as one name;
and a word the reader does not know that is not a drug ("ovarian suppression", the "T" of "AC
then T") is kept as a drug name. Both show as "partly recognised" or "split from the name", and
the line's reason says so.

One limit that stating the drugs does not lift: a drug the kit counts as given alongside is
never a line's drug, even where it is the treatment (a myeloma course recorded only as
dexamethasone). Such a course is listed under its name with no drug: it joins the line running
at its start, adds no dates to it, and never starts a line (below). That is how the kit counts
drugs so that one regimen written several ways reads the same; it says nothing about what the
drug does.

A course with no drug that is not a drug given alongside is different. A course of local
treatment recorded as a treatment entry ("Radiotherapy", "Surgery") cannot be told from a
course whose drugs are not named ("Chemotherapy"), so it is placed by its dates like any other
course: with no line to join it starts one, with no drug named and its reason saying so; and
when it joins a line it adds its dates to that line, so "Radiotherapy" recorded to a later date
moves the line's end, and "Chemotherapy" with no stop date keeps the line open. Record a local
treatment as an event, or state `details.line` or `details.drugs`, to keep it out of the count.

## The functions

| Function | Returns |
|---|---|
| `courses(file)` | each active treatment entry: name, drugs and `drugs_from` (above), `alongside` (the drugs it names that are counted as given alongside), `unread` (words of its name left unread when `details.drugs` states only such drugs), start, end or "no stop date recorded", intent, the stated line, why it stopped, the entry id |
| `lines(file)` | the lines in order of their start: number, label, drugs, start, end or "no stop date recorded", the courses in it, how it was decided, its evidence label, the reasons for each placement, its `uncertainty_note`, and a note when only some courses state a line |
| `durations(file)` | per line: days on treatment, days to the next line's start (or "open"), and why a course was left out of the arithmetic; after the lines, each course that is in no line, with its reason |
| `swimmer(file)` | `bars` (the dated lines) and `marks` (typed events, response time points, raised marker alerts), each with date, day, label, entry ids and `on_line` (the bar running at its date) |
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
- A course that names only drugs given alongside (a bone agent, a corticosteroid, an antiemetic)
  never starts a line by the rule. It joins the line running at its start when the rule would
  place it there, and it adds no dates to that line: a bone agent with no stop date beside a
  line that stopped does not keep the line open, and does not shorten the gap before the next
  course. With no line to join (it is the first course in the record, or the last line ended
  longer ago than the rule's gap) it is in no line: `durations` lists it with the reason, the
  summary counts it, and the swimmer draws no bar for it. So "Denosumab" recorded before
  "Letrozole + palbociclib" leaves the endocrine course as line 1. One exception: a line the
  record itself states for such a course (`details.line`) is kept as stated, and its text says
  "no drug named" with the drug it names.

## The rules (`RULES`)

| Rule | Window | Gap | Cancers | Source |
|---|---|---|---|---|
| Meng 2021, metastatic NSCLC | 28 days | 180 days | metastatic non-small cell lung cancer (`LineRule.population`), the paper's population: files whose cancer is named `non-small cell lung cancer`, `non-small cell lung` or `nsclc` (hyphens and case ignored); a file named just `lung` gets the default rule | Meng W et al. JMIR Med Inform 2021;9(10):e29017, doi:10.2196/29017, the refined algorithm; read in full text (PMC8548977) on 2026-11-16 |
| default rule (placeholder) | 28 days | 120 days | every other cancer | placeholder, not validated for any cancer |

What the Meng rule leaves out here: the paper's substitutions (cisplatin and carboplatin,
paclitaxel and albumin-bound paclitaxel), continuation and switch maintenance drugs, and the gap
exceptions for tyrosine kinase inhibitors. `LineRule.not_applied` holds that text; it is in the
rule's source, in the `uncertainty_note` and in the reasons of every line the rule decided. The
default rule has nothing to leave out (`not_applied` is empty); its lines still carry the note
that another rule can draw them otherwise.

Checked and not shipped: Grady CB et al., Pharmacoepidemiol Drug Saf 2024;33(12):e70049,
doi:10.1002/pds.70049 (metastatic NSCLC; read in full text, PMC11588435, on 2026-11-16): a
28-day window, a 90-day window for angiogenesis inhibitors, and a 60-day gap. It is verified, but
one cancer gets one rule, and its gap disagrees with Meng's 180 days. A project that prefers it
adds `LineRule("Grady 2024, NSCLC", 28, 60, (...), Source(LITERATURE, ...))` before the Meng row
(the first rule that covers a cancer wins). The research note's other sources (a 90-day gap,
Innovations in Pharmacy 2025; a 45-day example, PharmaSUG 2024) were not read and are left out.

## Durations

Time on treatment runs from a line's start to its end. A line with no stop date recorded is
measured to the file's last dated entry (any start or end), with the wording above. Time to next treatment runs from
a line's start to the next line's start; the last line's is open. These are plain arithmetic on
the recorded dates; censoring and death belong to the outcomes module.

## The swimmer

One bar per dated line, coloured by its drugs; a bar with no stop date recorded ends at the
file's last dated entry with a triangle, and the caption says its true length may differ. The
bar's tooltip shows the stop ("no stop date recorded" when there is none) apart from where the
bar is drawn to ("<date>, the file's last dated entry"). Marks sit on the line running at their date ("Off treatment" otherwise):

- events whose `details.type` is one of `EVENT_TYPES`;
- the response workbench's time points (its findings keyed `response:<date>`, with the response
  course when it is past the first), when that workbench is registered. The response course is
  that workbench's own numbering (a course breaks at progression or at a higher stated line), so
  it can differ from the line numbers here; the caption says so;
- the labs workbench's raised rise alerts (keys `labs:<analyte>:rise:<rule>`), when registered.

Other workbenches are read inside `swimmer` through `workbench.load_all()` and the registry, and
skipped when absent.

## Findings

| Key | Label | What |
|---|---|---|
| `treatment:line:<n>` | observed when stated, model inference when a rule placed any course | the line, its drugs, dates and why it stopped; `detail.value` is the days on treatment, and `detail.stop_recorded` says whether that is a recorded duration (true) or a count to the file's last dated entry for a line with no stop date recorded (false) |
| `treatment:line:unnumbered:<entry id>` | model inference | a reconstructed line the record's numbers leave no room for |
| `treatment:current` | as the line | the latest line with no stop date recorded, else the latest to end; `detail.stop_recorded` as above |

Finding texts cut each drug name to 40 characters. The page shows each line's uncertainty
note in the lines table (the findings table at the bottom shows texts, not `detail`).

No alerts. `methods()` lists the stated-line rule, each `LineRule` with its source and cancers,
and the duration arithmetic.

## Left out

Dose intensity (no dose data in the contract yet), licensed regimen vocabularies (ATC, HemOnc),
the Meng exceptions above, line 0.5, and any wording that suggests a next treatment.
