# Across tests

The `crosstest` workbench (`tumorkit/workbench/crosstest.py`, page `app/views/crosstest.py`) reads
a patient's tests together instead of one at a time. It says where two sources in the record
disagree and what the record lacks or holds only in an old value. It shows both sides of a
disagreement and never says which one is right. It never suggests a test or a treatment, and it
runs no model.

## What it compares (`RULES`)

Every rule reads `file.active`, so a withdrawn entry stops counting, and `file.at(n)` gives the
answer as it was at version `n`. Only dated entries are compared, because each rule needs an
order in time. Reference material (`evidence` entries) is never a test here.

| Rule | Compares | Alert |
|---|---|---|
| `doc-vs-doc` | the same fact name (in any case) with a different value in two documents; the newest statement against the newest earlier one that differs, with both sentences. Not the facts that may differ by specimen (`documents.MANY`: the tumor size at biopsy and at excision, the specimen). No alert, because the documents workbench raises `doc:<name>:conflict` for the same disagreement | no |
| `doc-vs-profile` | the newest document's value of a fact named like a profile field (stage, diagnosis, a biomarker) against the profile; a stage is compared by group and letter (stage 0 only after the word "stage" or as the whole value), a stage text with no group is not compared, a diagnosis agrees when one text holds the other, and a biomarker must match word for word, so "positive" and "Positive (95%)" are reported | yes |
| `marker-vs-imaging` | a raised labs rise alert while the newest stated imaging read is response or stable; or progression while every marker with a rise rule is flat or falling, counting a marker only when its newer value is dated on or after the previous stated read. Only for a cancer the labs workbench has a rise rule with a source for (today: EGTM, breast) | yes |
| `variant-gone` | a variant in an earlier sequencing result and absent from the newest one; the sentence says whether the assays match, and when the later panel does not list the gene | yes |
| `treatment-open` | a treatment with no end date while a later treatment has started. When both state their `line`, only a later one of a higher line counts; when either does not, the sentence says the two may be given together | no |
| `before-diagnosis` | a test result dated more than 90 days before the earliest diagnosis event (an event of type `diagnosis`, one whose name mentions a diagnosis, or one named as the profile's diagnosis, so a comorbidity's FHIR Condition is not taken for it). The 90 days is a placeholder (`BEFORE_SOURCE`) and the sentence says so; the work-up is routinely dated days before the diagnosis | no |

A disagreement is `observed`: both sides are in the record. An alert has consequence 2, the
rule's trust (moderate for all three, with the reason) and opens the newer of its entries. The
marker rule's alert carries the labs rise rule's `Source` as its threshold; the others rest on
observed facts and have none.

`discrepancies(file)` returns, for each: `rule`, `key` (`crosstest:<rule>:<stable parts>`), a
plain `text`, the two `sides` (each `entry_id`, `date`, `source`, `says`, `sentence`; the profile
side has no entry or date) and `threshold`.

## What the record lacks (`GAP_RULES`)

Each gap is a fact about the record, worded as one, never as a request.

| Rule | States |
|---|---|
| `none-recorded` | no lab result, sequencing result, imaging, or report or note is recorded |
| `stale` | the newest imaging is older than 12 months, the newest lab result older than 6, counted to the version's date (in a relative file, to the newest entry). Both cutoffs are placeholders and say so |
| `one-value` | a marker with a rise rule for the file's cancer has fewer than two dated values |
| `profile-missing` | the profile has no diagnosis or no stage |

`gaps(file)` returns `rule`, `key`, `text`, `entry_ids` and `value` (months, for a stale test).

## How it fits

It imports the labs and imaging workbenches inside its functions and reads every other entry
itself, with each `details` value type-checked, so a hand-edited file does not crash it. It never
calls `timeline.all_findings`, `timeline.all_alerts` or `workbench.load_all`: it is registered
among the workbenches, so that would recurse.

To add a comparison, add a `Rule` to `RULES` and its function to `_CHECKS`. A gap check is written
into `gaps()` itself; add its `Rule` to `GAP_RULES` so the Methods page lists it. A rule from a
source about one cancer sets `cancers` and a `Source`.

## Where it came from

The ideas of `discrepancies` and `uncertainty_reducers` in MuFFLe++ `src/muffle/crosstest.py`
(MIT). Kept: marker against imaging (with the EGTM rule through the labs workbench), documents
against each other and against the record, both sides named. Left out: the breast rules that need
an omics layer, a slide or a model (ERBB2 copy number, ESR1 RNA and protein, PAM50 against ER,
slide immune pattern against RNA), the risk model against the markers, and every "what would
reduce uncertainty" test suggestion; a gap here states what is missing instead.
