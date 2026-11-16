# Review marks

Status: **implemented** (v0.2). Code: `tumorkit/review.py`, page `app/views/review.py`.

A reader marks any finding or alert as **agree**, **disagree** or **unsure**, with a note. The
marks are the first step toward learning from the people who read an app's findings: they show
which rules readers disagree with most. **Nothing trains on them** and no rule, threshold or
alert changes because of a mark. A share disagreed is a count of readers' judgments, not a
measured error rate.

## Where the marks live
`reviews/<file id>.jsonl` in the store's folder, beside the patient files. One JSON object per
line, append only. A mark never changes a patient file, and `Store.ids()` (which lists `*.json`
at the top of the folder) never mistakes the `reviews/` folder for one.

| Field | Meaning |
|---|---|
| `file_id` | the patient file's id |
| `key` | the `Finding.key` or `Alert.key` the mark is on |
| `what` | `finding` or `alert` |
| `verdict` | `agree`, `disagree`, `unsure` or `withdrawn` |
| `note` | free text, at most 2000 characters, kept as typed |
| `by` | the name typed in "Marked by" (default `reader`); nothing checks who typed it |
| `at` | ISO date and time, UTC |
| `version` | the file's version when the mark was made |
| `workbench` | the workbench that produced the finding (an alert: the one it opens) |
| `text` | the finding's or alert's words then, cut to 300 characters |

- The **latest** mark on a key is its current mark. A **withdrawal** is one more line: nothing
  is erased.
- A mark is tied to the key, which is stable across versions, so it carries over to new
  versions. A finding and an alert that share a key (a lab rise, a document conflict) state the
  same thing and share one current mark.
- A mark whose key no longer comes out of any workbench is **stale**: the record or a rule
  changed since. The page lists stale marks apart.
- A damaged line (cut short by a crash, edited by hand) is skipped and counted by
  `Ledger.problems()`; the next append starts on a new line.
- A finding or an alert without a key cannot be marked and is not listed. A key is at most 300
  characters.
- Deleting a patient file leaves its marks in the ledger. The store never gives an id twice
  (`Store.next_id`), so a new patient never inherits an old patient's marks.

## The summary
`review.summary(marks)` counts each key's latest mark once, per workbench and rule family (the
key's first two parts, such as `labs:CA 15-3`), and gives the share disagreed. Under 5 marks it
says "too few to read": a placeholder cut-off (`review.MIN_MARKS_SOURCE`), not validated.

## In the app
- With a patient open: every finding and alert with its latest mark, a note box and three
  buttons; then the stale marks.
- With none open: where readers disagree (the summary), the latest 50 marks and a CSV of every
  mark (`review.export_rows`; a cell a spreadsheet would run as a formula gets a leading `'`).
- `mark_controls(file, item, ledger, key)` draws the buttons for one finding or alert, for any
  workbench's page.

## Left out
Accounts and sign-in, and any training on the marks. Learning from marks made on real patients
needs consent, ethics approval and data agreements first.
