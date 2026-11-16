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
Otherwise the course name is read a word at a time, in this order:

1. Everything in parentheses is cut ("Pemetrexed (Alimta)", "(AUC 5)"); `²` is read as 2.
2. Doses are removed before any split, so "mg/m2" never becomes a separator: a number with a
   unit (mg, g, mcg, ug, iu, unit, units, ml, auc) and an optional `/m2`, `/kg`, `/day` or `/d`;
   "AUC 5" and "AUC5"; a bare number.
3. The name is split on `+`, `/`, `,`, `;` and the words "and", "plus", "with" and "then".
4. In each part, words that are not drug names are dropped one at a time, from data with a
   reason for each (`NOT_DRUG_WORDS`, `NOT_DRUG_SHAPES`): schedule and cycle words (weekly,
   daily, every, twice, once, bid, tid, cycle, day, week, maintenance, induction, q3w, qw, x6,
   C3, C3D1, D1, D1-14), routes (iv, po, sc, oral, subcutaneous, intravenous, infusion,
   injection), joining words (followed, by, on, in, of, for, at), course words that name no
   drug (chemotherapy, chemo, radiotherapy, radiation, surgery, immunotherapy, therapy,
   treatment, regimen), units, diluents (saline, dextrose), hyaluronidase, the x and q of a
   schedule written with a space ("x 6", "q 3 weeks"), and a word that starts with a digit and
   is not a drug code ("3-weekly", "5FU"). A trial arm's label ("Arm A:") is cut before the
   split. A drug code is 1 to 2 digits, a hyphen and 1 to 3 letters that are not
   a unit (`5-FU`, `6-MP`). Punctuation around a word is stripped first.
5. The kit's shared list (`tumorkit.drugs.agents`) is run on the part. The names it recognises
   are taken out; words left over are kept together as one more drug name. So `drugs_from` is
   "recognised in the name" (every part recognised), "partly recognised in the name" (something
   recognised, something kept as written), "split from the name" (nothing recognised; the
   part's words are the drug name), or "no drug name read".
6. A part with nothing left is no drug. A course with no drug at all is placed by its dates
   alone, and its reason says so.

Whenever a rule places a course, the reason says when the drug names of that course, or of a
course already in the line it was compared with, were read from a name and not all are in the
kit's list, and asks to set `details.drugs`.

The kit's list is not exhaustive (it began as a breast list: no pemetrexed, ramucirumab,
osimertinib or nivolumab) and holds no synonyms. **A brand name or an abbreviation the list does
not hold counts as a different drug from its generic name**: "5-FU" then "Fluorouracil" reads
as two drugs, "Herceptin" then "Trastuzumab" as two, until `details.drugs` states them. Synonyms,
brand names and regimen acronyms belong in `tumorkit/drugs.py`, not here.

Two limits of the reading that stay until `details.drugs` states the drugs: two drugs the list
does not hold, written with no separator between them ("Drugx Drugy"), are read as one name;
and a word that is neither a drug nor in the data above is kept as a drug name. Both show as
"partly recognised" or "split from the name", and the line's reason says so.

## The functions

| Function | Returns |
|---|---|
| `courses(file)` | each active treatment entry: name, drugs and `drugs_from` (above), start, end or "no stop date recorded", intent, the stated line, why it stopped, the entry id |
| `lines(file)` | the lines in order of their start: number, label, drugs, start, end or "no stop date recorded", the courses in it, how it was decided, its evidence label, the reasons for each placement, its `uncertainty_note`, and a note when only some courses state a line |
| `durations(file)` | per line: days on treatment, days to the next line's start (or "open"), and why a course was left out of the arithmetic |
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
