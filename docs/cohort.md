# Across the files: worklist rows, search, similar files, where a patient sits

Code: `tumorkit/cohort.py`; page: `app/views/cohort.py` (`render(file, store)`). Tests:
`tests/test_cohort.py`, `tests/test_app_cohort.py`. Adapted from MuFFLe++ `src/muffle/cohort.py`.

All of it is lookups over what the files record. No model is trained or run, nothing is a
prognosis, and no statistic on outcomes is computed. Alerts come from whatever workbenches are
registered when a function runs (`overview.queue`), so a new workbench's alerts show up here
without a change.

**Synthetic files are compared only with synthetic files** (in `similar` and `position`); public
and local files are compared with each other. A hand-written value never enters a real
patient's comparison, and a real patient never appears in a synthetic one's.

## Functions

| Function | Returns |
|---|---|
| `load(store)` | every readable file, in id order; the others are skipped (`store.problems()` says why) |
| `row(file)` | one worklist row, plain JSON types (below) |
| `table(files)` | `row` for each file, in the order given |
| `strip(files, rows=None)` | (`rows`: the files' `table`, when the caller has it) `files`, `by_cancer`, `by_stage` (`"not recorded"` when the profile has none), `with_alerts`, `problems`, and the counts `synthetic`, `public`, `local` |
| `search(files, query, *, kinds=None, limit=50)` | hits `{file, entry, kind, matched, snippet}` |
| `similar(files, file, *, k=5)` | the `k` files sharing the most with `file`, with reasons |
| `position(files, file, analyte)` | where the file's latest value sits, or the reason it cannot |
| `latest_labs(file)`, `features(file)` | what `row`, `similar` and `position` read, for a page or a test |

### A row
`id`, `title`, `cancer`, `kind`, `stage` and `diagnosis` (from the profile; None when missing or
not text or a number), `versions`, `last_date` (the latest dated active entry), `counts` (active
entries per kind, evidence entries included), `alerts` (every alert the workbenches raise now),
`top_alert` and `top_consequence` (the first of `overview.queue`), `labs` (`{analyte: {value,
unit, flag, date}}`, the latest value as the labs workbench reads it) and `problem`. When a
workbench raises on a file, the row is still given with `alerts` None and `problem` saying why.

## Search
Case-insensitive, as plain text (never a pattern, so `p.H1047R`, `(clinical)` and `[` are
literal). Searched: every active entry's name and result, each fact as `name: value. sentence`,
each variant as `gene change`, each imaging read as `status` plus the new sites named, and each
profile value (an object such as biomarkers as `ER: positive`). Alerts and findings are not
searched; the entries they rest on are.

Each hit names the file, the entry id (or `"profile"`), the entry kind, what matched (`name`,
`result`, `fact grade`, `variant`, `imaging read`, `profile stage`) and a snippet of at most 120
characters around the match. Files come in the order given, the profile first, then entries by
date, at most `limit` hits. `kinds` (a kind, or a list, tuple or set of them) keeps only those entry kinds (`"profile"` for
the profile); anything else is no filter.
An empty query, a query over 200 characters or one that is not text finds nothing. 500 files
take a few milliseconds.

## Similar files
`features(file)` per feature, compared without case or extra spaces; the score adds the weight
for each item the two files share:

| Feature | Items | Weight |
|---|---|---|
| cancer | the file's cancer | 3 |
| stage | the profile's stage, as written | 2 |
| variant | each variant as gene plus change | 2 |
| gene | each gene with a variant | 1 |
| lab flag | each analyte whose latest value is high or low | 1 |
| treatment | each drug of each course as the treatment workbench reads it (a brand name, an abbreviation and a regimen acronym as their generic drugs, so "Herceptin 6 mg/kg" and "Trastuzumab" are one); the course's name when no drug was read | 1 |
| fact | each documented fact as name plus value, without the facts that belong to one specimen (`documents.MANY`: a tumor size, a margin, a node count) | 1 |

A shared variant also shares its gene, so it counts 3. The weights are **placeholders**
(`WEIGHTS_SOURCE`, `model.PLACEHOLDER`): chosen by hand, not tuned or validated. Each result
carries its `reasons` (`{feature, shared, weight, points}`), a `text`, `weights: "placeholder"`
and `method` ("a lookup on what the files record, not a model"). A file that shares nothing is
left out, the file itself never appears, and ties go by file id. It says which files look alike
on these items, nothing about how either patient will do.

## Where this patient sits
`position(files, file, analyte)` always returns a dict. It compares the file's latest value of
the analyte with the latest values of the files of the same cancer (and the same side of
synthetic) in the same unit; files in another unit are left out and counted (`other_units`).

- With at least 5 files comparing (this one included): `rank` (1 is the lowest; equal values
  share the lower rank), `percentile` (the share of the other files with a lower value, ties
  counted half), `median` of the group and `text`.
- Otherwise: `reason` ("1 synthetic file of colorectal cancer holds CEA in ng/mL; a position
  needs at least 5") and no `rank`. A caller checks `"rank" in result`.

The minimum of 5 is the brief's, a display rule: fewer values say nothing about a position.

## The page
With no file open: the counts, one search box (each hit has **Open**, which opens the entry's
workbench, or the file for a profile hit; the first 50 hits are shown and the page says when
there are more) and the table with filters by cancer, stage and "has alerts" (select a row to
open the file; a relative file's last entry reads "day 120"). Files a workbench cannot read are
listed under the table whatever the filters. The rows are computed once for the counts and the
table. With a file open: **Patients like this one** and
**Where this patient sits**. Every row marks a synthetic file as synthetic.

## Known limits
- The search is a substring: a word worded differently is missed, and a negated sentence
  ("no bone lesions") matches `bone`; the snippet always shows the text.
- When case folding changes a text's length (German ß), the snippet starts at the text's start
  and may not show the match.
- A stage is compared as written: "II" and "stage 2" are different stages.
- Similarity and position read only what the files hold; a sparse file shares little.
