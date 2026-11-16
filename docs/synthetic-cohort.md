# A synthetic cohort: many plainly synthetic patients

Code: `tumorkit/synthetic_cohort.py`; word lists: `tumorkit/examples/cohort/<cancer>.json`; tests:
`tests/test_synthetic_cohort.py`.

The two hand-written stories (`tumorkit/synthetic.py`) show every part of the kit on one patient
each. The views across patients (the cohort, similar files, survival curves, waterfall plots) need
dozens. This generator makes any number of them, each with a whole course over time.

## What it is for, and what it is not

**It is for exercising views and tests.** Every workbench, the timeline and the views across
patients get files with lines of treatment, serial labs, scans with lesion measurements,
sequencing, progression and death or last contact, some of them with layers missing on purpose.

**It is not a model of disease and not a source of statistics.** The numbers are drawn at random
from ranges chosen for one purpose only: that each record reads one way and its parts agree with
each other. No range comes from data about patients. Drug, gene and variant names are real words
used as labels, picked from each list at random: nothing in a file or a list states a frequency,
an indication, a treatment sequence or an outcome. Drug names have no pairing to the file's
variants or histology, and the lists hold no drug restricted to a biomarker or a histology, so a
regimen never sits beside a variant or a diagnosis that would rule it out. A survival curve drawn
on these files describes the generator, not a disease.

## How a file says it is synthetic

- `kind` is `"synthetic"`, the title is `Synthetic patient <cancer> <index>`, and the id is
  `SYNC-<CANCER>-<nnn>` (the two stories keep `SYN-BREAST-001` and `SYN-CRC-001`).
- The dates are relative: day 0 is the diagnosis, counted from the kit's plainly fake anchor
  (`model.RELATIVE_ANCHOR`), and the app shows them as "day 120".
- Every entry's `source` is `synthetic cohort`, every version's author too, and each event's note
  starts with "Synthetic".
- The profile's `synthetic_course` (`synthetic_cohort.COURSE`) names the archetype the generator
  played, so a test can check what the file should show. It is the generator's label, not a
  clinical or outcome field, and its name says so.
- Each word list starts with a field `synthetic` that says it is made up for demonstrations and is
  not a statistic about real patients (`tests/test_synthetic.py` checks every file under
  `tumorkit/examples/`).

## Use

```python
from tumorkit import synthetic_cohort
from tumorkit.store import Store

files = synthetic_cohort.build(60, cancers=["breast", "lung"], seed=7)   # list of PatientFile
one = synthetic_cohort.patient("ovarian", 3, seed=7)                    # the same file every time
written = synthetic_cohort.write(Store("workspace"), 60, seed=7)        # ids written
```

```
python -m tumorkit.synthetic_cohort workspace --n 60 --seed 7 --cancers breast,lung
python -m tumorkit.synthetic_cohort --help
```

`CANCERS` lists the cancers with a word list (breast, colorectal, lung, ovarian, prostate). `build`
takes the cancers in turn, so `build(6, cancers=["lung", "prostate"])` gives lung 1, prostate 1,
lung 2 and so on. `write` and the command line keep a file already in the folder under the same
id (with whatever was imported or withdrawn in it); `write(..., overwrite=True)` writes it again.
On the same Python version, the same seed gives byte-identical JSON (the `random` module promises
no more across versions); another seed gives other patients. 200 patients take a few seconds at
most. `cancers` is a list or a tuple: a set has no fixed order, so it would not give fixed ids.

## A course

Each patient is built through `model.new_file` and `add_version`, one version per visit in date
order, so the version history reads like a course: diagnosis on day 0; a baseline scan and blood
tests in the next two weeks; tissue sequencing reported a week or three later; a first line of
treatment; a scan every 8, 9 or 12 weeks with blood tests; and the end of the record. A line that
stops is recorded open first, then withdrawn and added back with its end date and `stopped_for`,
the way a real record is corrected.

The course follows one of four archetypes (`ARCHETYPES`), chosen by the seed:

| Archetype | Lines | Scans | Ends with |
|---|---|---|---|
| responds then progresses | line 1 stops for progression; line 2 | target sum falls 35 to 55%, holds, then grows | death, or last contact still on line 2 |
| stable for long | one line, or a switch after a stop for toxicity | 6 to 10 scans within 4% of baseline | last contact |
| progresses early | line 1 stops at the first scan; line 2 stops for progression | growth at the first scan, again on line 2 | death |
| responds and stays | line 1 completed; then surveillance | target sum falls 45 to 70% and stays there | last contact |

What agrees with what:

- A scan that shows growth has an event of type `progression` on the same day, and its target sum
  is drawn 40 to 50% (and at least 10 mm) over the smallest sum since baseline or the last
  progression, a margin that survives rounding each lesion to whole millimetres; a stable stretch
  stays clear of the RECIST 1.1 cut-offs (a 30% fall, a 20% and 5 mm rise), so the response
  engine reads it one way. A test checks the recorded sums against the 20% and 5 mm rise over
  five seeds. The scan just before a growth, the latest sum before the growth, is never dropped
  or left unmeasured. The report text, at most two sentences, states the same read,
  and `details.read` is what `imaging_report.imaging_read` makes of it.
- The cancer's marker follows the target sum, and a month before a scan that shows growth it is
  already higher than the value before.
- A new line starts after the previous one stopped (for progression or toxicity); its `line`
  counts from 1. Every line starts at most 21 days after a scan with every target measured (its
  baseline for the response engine), and that scan is never dropped or left unmeasured. Nothing
  is recorded after a death, and the death comes after the last scan.
- A lesion keeps its id from scan to scan (`L1`, `L2`, ...); a new lesion gets the next id, role
  `new`, and stays in the later scans. At most four targets and two per organ, the lymph nodes
  together counting as one organ, as in RECIST 1.1; nodes are measured by their short axis.
- A lesion's `state` is one of the kit's words (`model.LESION_STATES`), and one the response
  engine takes for its role (`response.ROLE_STATES`): "measured" for a target, "not evaluable"
  for a target with no measurement at a scan, "present" for a non-target or a new lesion.
- On a second line, the scans where the generator holds the disease steady read stable disease
  through `response.timepoints` (a test checks this over five seeds). The second course's baseline
  is line 1's last scan (after a progression, the scan that showed growth), with line 1's roles,
  because that scan is also line 1's last time point. Its targets are not chosen again,
  so a node that shrank under 15 mm or a lesion under 10 mm can stay a target, and
  `response.checks` says so.
- Every lab entry is built by `labs_reference.lab_entry`, so it has its unit and an interval: the
  reference table's when it has the analyte, otherwise the made-up lab report's own interval from
  the word list (for PSA and CA-125 today).

Layers left out on purpose, because real records are incomplete and every workbench must cope:
no sequencing (about one patient in four), a single marker value, a missing follow-up scan, a
target lesion not evaluable at one scan, and a record that does not state the line of therapy
(about one in five). About half of the patients who progress have a plasma sample at the first
progression with one more variant.

## A word list

`tumorkit/examples/cohort/<cancer>.json`, the first field `synthetic`:

| Field | What it holds |
|---|---|
| `cancer` | the cancer's name in lower case, the file's name |
| `diagnosis`, `sex`, `stage` | the profile's text; one picked at random from each list |
| `marker` | `analyte`, `unit`, and `high`: used only when the reference table has no interval |
| `regimens` | lists of drug names; two picked at random, in random order, for the lines |
| `variants` | `gene`, `change`, `consequence` (Sequence Ontology) |
| `sites` | `site`, `node` (measured by short axis), `measurable` (bone is not) |

A new cancer is a new file here; `CANCERS` finds it. A non-node site that shows up as a new
lesion must be one the imaging read knows (`imaging_report.SITE_WORDS`), or the scan's text names
no new site.

## Left out

Any claim of realism. Free-text reports longer than two sentences. Images. Documents and
pathology reports. Doses.
