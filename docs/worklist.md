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
| `alerts` | every alert in queue order: key, what, consequence, evidence, `open` |
| `open` | alerts without a current review mark (`review.Ledger`; any verdict closes one) |
| `updated`, `latest_event` | the latest version's time and event |

`alerts` and `open` are None when a workbench cannot read the file; the list then names it under
"Files that cannot be read".

**Order.** By what the record holds, never by a score that ranks patients (there is no risk
column): `Open alerts` (the highest consequence among open alerts, then how many), `Last change`
(the latest version), `Stage` (the leading Roman numeral of the stage a profile states: no staging
table is shipped), `ID` (numbers as numbers). Each sorts in its natural direction (largest or
newest first; ids up) and `reverse` flips it. A row without the value stays last either way; ties
keep the order given.

**Filters.** A search (every word in the id, title, cancer, stage, diagnosis, genes or
workbenches; at most 200 characters), stages, genes (any), workbenches held (every one), open
alerts only, file kind.

**The address.** The list's state is in the address beside the shell's `view` and `patient`:
`q`, `stage`, `gene`, `holds`, `kind`, `open`, `sort`, `rev`, only those not at their default
(`worklist.to_address`, `worklist.from_address`). A value the list does not offer, a sort word it
does not know, or a query over 200 characters is dropped. The widgets are not bound to the
address: the list reads it into the widgets and writes it back after them. `ui.go` to a file keeps
only `patient` and `view`; when the list opens again with no filter in the address, it puts back
the filters this session last wrote. "Clear filters" resets them.

**Fast with many files.** Each row is cached on the file's path, its modification time and its
review marks' modification time, so typing in the search box, changing a filter or a sort runs no
workbench. A new mark or a new version rebuilds that one row.

**Changed since you opened it.** When a file is opened from the list, the list keeps what its row
held (versions, open alert keys) in the session only; nothing is written beside the files. The
column then names new versions and new open alerts.

## The comparison of two versions

`compare.compare(file, a, b)` is `timeline.diff` (older version first, whatever order is given)
plus:

- `findings_changed[]` with `inline` (`timeline.inline`'s changed words) and `whole` (true when the
  texts share too little, `timeline.similarity` below 0.6: show both whole);
- `alerts_reworded`: an alert with the same key in both versions and other words, or a lone alert
  without a key cleared and a lone one raised by the same rule for the same workbench and entry;
  these are taken out of `alerts_raised` and `alerts_cleared`. Two alerts with different keys are
  two alerts, never a rewording;
- `cards_changed`: the workbench summaries whose headline, lines or count differ;
- `counts` and `snapshot` (a comparison is two snapshots of the record, not a trend).

`compare.summary_line(d)` says it in one sentence; `compare.delta_line(file, n)` says what version
`n` changed since the one before.

Left out from MuFFLe++: the risk delta (no risk model in the kit) and the summary note's sentences
(the case note is not stored in the file).
