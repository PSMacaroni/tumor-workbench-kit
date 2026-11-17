# The worklist and the comparison of two versions

Two screens a clinician lives in: the patient list (`app/views/patients.py`, over
`tumorkit/worklist.py`) and the timeline's comparison of two versions (`app/views/timeline.py`, over
`tumorkit/compare.py`). Adapted from MuFFLe++ `src/muffle/overview.py` (the list half) and
`src/muffle/version_diff.py` (MIT); see `NOTICE.md`.

## The worklist

One row per file: `cohort.row` (id, title, cancer, kind, stage, diagnosis, versions, last entry,
counts, labs) plus:

| Key | What |
|---|---|
| `holds` | the registered workbenches that open one of the file's active entries |
| `genes` | the genes of the variants its sequencing entries record |
| `alerts` | every alert in queue order: key, what, consequence, evidence, `open`, `changed_since_marked` |
| `open` | alerts without a current mark on an alert (`review.Ledger`; any verdict closes one), or whose words today differ from the words that were marked; a mark with no words (`Mark.text` left "") closes its alert and never counts as changed |
| `changed_since_marked` | how many open alerts were marked but reworded since (an alert keeps its key across versions, so "rose to 44" marked at one version reopens as "rose to 80"); the top open alert can be one of them |
| `updated`, `latest_event` | the latest version's time and event |

`alerts` and `open` are None when a workbench cannot read the file; the list then names it under
"Files that cannot be read".

**Order.** By what the record holds, never by a score that ranks patients (there is no risk
column): `Open alerts` (the highest consequence among open alerts, then how many), `Last change`
(the latest version), `Stage` (0, I, II, III or IV at the start of the stage a profile states,
with an optional A to C and digit, as in "IIIC1"; a word such as "Indeterminate" or "In situ" has
no stage and sorts last; no staging table is shipped), `ID` (numbers as numbers). Each sorts in its natural direction (largest or
newest first; ids up) and `reverse` flips it. A row without the value stays last either way; ties
keep the order given.

**Filters.** A search (every word in the id, title, cancer, stage, diagnosis, genes or
workbenches; at most 200 characters), stages, genes (any), workbenches held (every one), open
alerts only, file kind.

**The address.** The list's state is in the address beside the shell's `view` and `patient`:
`q`, `stage`, `gene`, `holds`, `kind`, `open`, `sort`, `rev`, only those not at their default
(`worklist.to_address`, `worklist.from_address`). A list's values are joined by commas, with `%`
and `,` inside a value written `%25` and `%2C`, so a stage such as "IIA, pathological" survives. A
value the list does not offer, a sort word it does not know, or a query over 200 characters is
dropped. The widgets are not bound to the address: the list reads it into the widgets and writes
it back after them. `ui.go` to a file keeps only `patient` and `view`; when the list opens again
with no filter in the address (back from a file, or the sidebar's "All patients"), it puts back the
filters this session last wrote. "Clear filters", beside the count of files shown, is drawn
whenever a filter is active (the sort is not a filter); it resets the filters and keeps the sort.

**Fast with many files.** Each row is cached on the file's path, its modification time and its
review marks' modification time, so typing in the search box, changing a filter or a sort runs no
workbench. A new mark or a new version rebuilds that one row, and a row runs each workbench once
(its alert queue is built once and handed to `cohort.row`). A file or reviews folder that cannot
be read counts as missing, so it never stops the list.

**Changed since you opened it.** When a file is opened (`patients.note_opened`, which the shell
calls on every file view, and the list's own table), the session keeps what its row held:
versions and its open alerts with their words. Nothing is written beside the files. The column
names new versions and new open alerts (an alert reworded since counts as new), says "no change"
when there is none, and "not opened in this session" when the file has not been opened.

## The comparison of two versions

`compare.compare(file, a, b)` is `timeline.diff` (older version first, whatever order is given)
plus:

- `findings_changed[]` with `changed` (words, evidence, detail, entries: a change of evidence
  label alone is shown), `inline` (`timeline.inline`'s changed words) and `whole` (true when the
  texts share too little, `timeline.similarity` below 0.6: show both whole);
- `alerts_changed`: an alert still raised that changed, with `changed` naming words,
  consequence, evidence or trust: the same id in both versions (its key, or for an alert without
  one its words, rule and what it opens, as `timeline.diff` matches them), or a lone alert without a key
  cleared and a lone one raised by the same rule for the same workbench and entry; these are taken
  out of `alerts_raised` and `alerts_cleared`. Two alerts with different keys are two alerts,
  never a rewording. The timeline shows them as "Alerts changed (still raised)" with each part
  before and after;
- `cards_changed`: the workbench summaries whose headline, lines or count differ;
- `counts` and `snapshot` (a comparison is two snapshots of the record, not a trend).

A version the file does not have gives an empty comparison whose `problem` says why; the timeline
shows the reason. `compare.summary_line(d)` says it in one sentence; `compare.delta_line(file, n)` says what version
`n` changed since the one before.

Left out from MuFFLe++: the risk delta (no risk model in the kit) and the summary note's sentences
(the case note is not stored in the file).
