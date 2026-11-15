# Examples

Everything in this folder is **synthetic**: written by hand for this kit, not taken from any
person or data set. The two stories exist to show every part of the kit on something that reads
like a record.

| Folder | Patient | What the story shows |
|---|---|---|
| `breast/` | `SYN-BREAST-001`, hormone receptor positive breast cancer | a tumor marker rise that meets the one shipped rule, a variant first seen in a later sample, two pathology reports that disagree on grade, a report that states progression, a corrected treatment line |
| `colorectal/` | `SYN-CRC-001`, colorectal cancer with liver metastases | a FHIR record as the way in, a marker above its interval with no rise rule for this cancer, a report that states response, a value typed by hand |

Each folder has a `story.json`: the imports in the order they happened, each with its route, its
file and its options. `tumorkit.synthetic` plays a story through the intake routes, one version
per step, so the examples are also an end-to-end test of the routes.

File formats with no place for a comment (CSV, MAF) say they are synthetic through their sample
ids (`SYN-...`) and this page; reports say so in their first line; the FHIR bundle says so in its
`meta.tag`.

To write the two patients into a folder of patient files:

```
python -m tumorkit.synthetic workspace
```
