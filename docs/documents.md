# Documents

Reports and notes, read into facts with the exact words each came from. Code:
`tumorkit/intake/facts.py` (the rules), `tumorkit/intake/document.py` (the route),
`tumorkit/workbench/documents.py` (the workbench), `app/views/documents.py` (the page).

## What a document entry holds

`document` and `pathology` entries (`tumorkit/model.py`):

| Key | What |
|---|---|
| `text` | the report's text (a PDF's text layer, or an OCR reader's text) |
| `facts` | `{name, value, sentence, field, rule, start, end}`: `name` is the label shown, `field` a stable key (`her2_ihc`), `rule` the rule that matched (`breast/her2_ihc`), `start` and `end` the offsets of the sentence in `text`, end exclusive: `" ".join(text[start:end].split()) == sentence`. Every fact of a report that says it was amended also has `correction: true` |
| `set_aside` | `{name, value, sentence, why}`: a match not kept as a fact, with `why` `negated`, `hedged` or `context` (a clause said of another person or an earlier disease, or inside a plan, a differential or a condition) |
| `rules` | the rule set's version (`facts.RULES_VERSION`), so a later rule change is visible |

The FHIR route (`fhir.py`) calls `facts.find` and gets the same facts; it does not store
`set_aside` or `rules`.

## The rules

Rules are data keyed by the cancer's name in lower case (`facts.RULES`). `general` applies to
every cancer; `breast` to breast files only. A rule for another cancer needs a source cited in
`facts.py`; none is shipped yet.

| Group | Facts |
|---|---|
| general | Tumor size; Grade (with its system named, or a differentiation phrase); pT, pN (also run together, `pT2N1a`; OCR's `pNO` read as pN0); Stage (as the report writes it: no staging table); Margins; Closest margin; Lymph nodes positive and examined (labels, `k/n`, `k of n nodes`, `(k/n)` after "lymph node", `Lymph nodes: k of n positive`); Lymphovascular invasion; Laterality; ECOG performance status |
| breast | Histologic type; Nottingham score and its three component scores; ER, PR, hormone receptors (status word, `ER+`, `ER/PR positive`, `ER and PR are negative`, `positive for ER and PR`), ER/PR %, ER/PR Allred score; HER2 (status, including `equivocal`), HER2 IHC (0 to 3+, `zero or 1+` kept as the band), HER2 ISH, HER2/CEP17 ratio; Ki-67 (% or low/high as written); laterality (the disease's side: `left breast carcinoma`, `Specimen: left breast`); specimen type |

Guards kept from MuFFLe++: a grade must name its system ("grade 3 neutropenia" is not one);
"T Stage: 2" (a form field) is not a stage; "Margins involved by ...:" (a form label) is not a
margin status; a receptor's percentage stops at the next receptor named; a status is never
derived from a percentage or a score; "positive is defined as" is not a result; a HER2 scoring
legend ("Negative 0-1+, Equivocal 2+") is not a result; a HER2 status word its own IHC score
argues against (positive with 0 or 1+, or 2+ unless amplified; negative with 3+) is not read. A
number that can be read two ways ("6,500", "2.3.4") and a range ("ECOG 0-1", "1-10%") are
refused.

### The one invariant

For the status of ER, PR and HER2, the HER2 IHC score, the percent facts and laterality: a fact
that is read equals what the report states. Reading nothing is always acceptable (the fact is
shown as missing and a person opens the report); reading the opposite, another receptor's value,
a control's value or a value the report takes back never is. So a rule that cannot be sure reads
nothing. `tests/test_facts_safety.py` builds sentences from a known truth (a status for each
receptor, in every written form, with notes, joined lists, labels after them, line breaks at
every boundary and four dash characters; amended reports; sides; bounds), enumerates them with
`itertools` and checks every read against the truth.

### Receptors

- **A status word** follows the name after one space, a colon, a dash standing apart or a hyphen
  attached on both sides: "ER positive", "ER: positive", "ER - positive", "ER-positive". Every
  dash character (hyphen, en dash, em dash, minus) is read as a hyphen.
- **A sign** is read only attached to the name ("ER+", "ER-", "HER2-") and only before the end, a
  separator (`, ; . )`, or a slash before the next name), a bracket or the next receptor's name;
  a "+" also before "&", "and", "or". A sign standing apart ("ER -", "PR: -", "ER + (95%)") is
  never read, "+/-" is neither sign, and a hyphen left hanging ("ER- and PR-positive",
  "ER-/PR-positive") is no sign: only the last receptor is read.
- **Line ends.** Windows line ends and the spaces after a line break make no difference. A line
  that ends in a dash runs on into the next when the next starts with a digit, a lower-case
  letter or a status word in any case ("ER -" then "Positive (90%)" is ER positive, 90%; "HER2 -"
  then "Equivocal (2+)" gives the score; "HER2-" then "Neu" is one name). A name with a dash
  attached and a status word after a space or a line break reads nothing ("ER-" then "positive",
  "ER-" then "Positive lymph nodes: 2/10"): it may be a broken compound or a sign before a label.
  Only before a capitalised word that is not a status word, or at the end of the text, is the
  attached dash a sign.
- **Joined names** ("ER/PR", "ER, PR and HER2", joined by `/`, `,`, `and`, `&`) are read by the
  list rules alone, in three shapes: one bare status word for all the names ("ER and PR
  positive"); one bare status word or one bare sign per name, as many as the names
  ("ER/PR/HER2: positive/positive/negative", "ER/PR/HER2: +/+/-"); and "positive for ER and PR".
  If a value carries a bracket, a percent or a score, the counts differ, a value is missing or
  the values go on in the next line, the list is refused: nothing is read for any of its names,
  and the list keeps its claim on the text, so no rule for one receptor reads inside it. No
  percent, Allred score, IHC score or ISH result is ever read from a joined list. A status word
  before "for" starts the next list ("ER and PR positive, negative for HER2" is ER positive, PR
  positive, HER2 negative), and one before another fact's label is that label's ("negative
  margins"). "Positive for ER and PR" ends before a name that has a value of its own ("negative
  for HER2, ER positive").
- **Controls.** Nothing inside brackets that name a control is read, nothing after the word
  control in its clause, and never the status word before it ("HER2 negative, positive control
  3+" is HER2 negative and no score).
- A HER2 status's own IHC score is looked for up to 120 characters on, into the next sentence.

A match is set aside as `negated` when a negation stands within 80 characters before it ("no",
"not", "without", "negative for", ...) or after it ("not seen", "absent", ...), and as `hedged`
when a hedge stands in that window ("possible", "suspicious", "?", "pending", "to be confirmed",
...). The window never runs past the next fact on either side ("no LVI, Ki-67 20%" keeps
Ki-67), never starts or ends inside a word, and a negation joined to a word by punctuation
("x(no residual") stays inside it. For breast, HER2 "equivocal" is a result category (ASCO/CAP,
Wolff et al., J Clin Oncol 2018), not a hedge, also with an IHC score before it ("HER2 2+
equivocal"). A match after a word that names a condition ("if", "unless"), a plan ("plan",
"recommend"), a differential, the history ("history of", "clinical history", "s/p"), a relative
or an earlier disease ("prior", "previous"), or right before it ("re-excision recommended"), is
set aside as `context`; a fact stated before the word stands ("ER positive, plan endocrine
therapy"). A relative, "contralateral" and a year as when it was cover the whole clause
(`facts.CONTEXT`, each row with its reason and scope). A relative is a family word used of a
person ("her mother", "in a sister", "a first-degree relative"), not the same word before a noun
of a thing ("sister lesion", "daughter cells") nor the adjective ("relative intensity"). The
earlier-result row is "prior", "previous", "previously", "remote", and "earlier" or "original"
with the noun of a result ("the original biopsy", "originally reported"): the bare words
"earlier" and "original" set nothing aside.

**Amended reports: the reader never picks.** In a report where any clause says addendum,
amended, corrected, revised or in error, the earlier-result row sets nothing aside anywhere, so
the value the report takes back and the value it keeps are both read, and every fact of that
report carries `correction: true`. Outside such a report, a value that only the earlier-result
row set aside is read after all when the report states another value of that fact ("ER negative
(previously reported as ER positive)" gives both): no value ever stands alone because the reader
chose it. A clause that says "in error" names what the report takes back, so its values are
held the same way: read beside another value of the fact, set aside when they are the only one
("ER positive was reported in error; the correct result is negative" reads nothing for ER,
because the correct value has no name beside it). The workbench shows the values side by side
("stated twice with different values in this report ...; neither is picked", `within`; three
values say "stated three times"), adds "the report says it was amended: read it" to every fact
of an amended report, and leaves a fact with two values out of `changes` for that report.

A bound is not a value, for a percent and for a size: a bound word ("less than 1%", "at least
2 mm", "less than or equal to 10%") or a bound symbol with or without "=", "/=" or a space
("<1 cm", "> 20%", ">= 90%", ">/= 90%"). "Favor" and "if confirmed" are hedges. A grade followed
by an adverse-event word ("grade 3 neutropenia", "grade 3/4 toxicity") is not the tumour's, and
a number that is one end of a range ("10 - 20%", "1 to 10%", "2-3 mm", "ECOG 1/2", "nodes
examined: 1,2") gives no fact.

**Laterality: the disease's side only.** A side is read from "Laterality: left", from a side or
"bilateral" directly qualifying the disease ("left breast carcinoma", "bilateral invasive ductal
carcinoma"; carcinoma, cancer, tumor, malignancy, disease, DCIS, LCIS), from the disease "of the
left breast", and from the specimen's label: after the word specimen ("Specimen: left breast,
lumpectomy") or at the start of a clause before a biopsy or an operation ("Left breast, core
biopsy"). Never before a hyphen ("tumor-free") or before screening or risk, never from a scan or
a procedure ("left breast MRI", "bilateral mastectomy"), and never from the specimen of an
operation done for another reason (prophylactic, risk-reducing, reduction, screening).

The rules run clause by clause: a clause ends at `.`, `!` or `;` followed by a space, at a line
break (see line ends above), or at "but", "however", "although", "except"; a clause longer than
500 characters is cut at spaces, not right after a dash. Whitespace is collapsed before a rule
runs, so a 200,000-character report is read in well under 2 seconds.

### What the reader does not read (the price of reading nothing when unsure)

- A sign standing apart from the name or before a word: "ER -", "PR: +", "ER + (95%)", "ER+
  breast cancer", "ER+PR+HER2-" (no separator), and one sign after joined names ("ER/PR+").
- "ER- positive" and a name with a dash at a line's end before a status word.
- Every name but the last of a hyphen left hanging ("ER- and PR-positive" gives PR only).
- A joined list whose values carry a bracket, a percent or a score ("ER/PR: positive
  (95%)/negative (0%)", "ER, PR and HER2 negative (triple negative)"), and any percent or score
  written in a joined list.
- A joined list followed by "by IHC" before its value ("ER/PR by IHC: positive"), and the last
  name of "negative for ER, PR, and HER2" (a comma before "and").
- Anything after the word control in its clause ("Appropriate controls, ER positive").
- A side named without the disease, the word specimen, or a biopsy or operation after the label
  ("Left breast: invasive ductal carcinoma", "left breast mass", "MRI of the left breast").
- In an amended report, an earlier result is read like any other fact; and a value a clause
  calls earlier is shown beside the report's other value of that fact, not set aside.

## The workbench

| Function | What |
|---|---|
| `facts(file)` | every fact of every active document, in date order |
| `conflicts(file)` | a fact stated with different values in two documents, every statement side by side; facts in `MANY` (tumor size, closest margin, margins, node counts, specimen, ECOG) may differ by specimen or visit and are left out; laterality is a conflict unless a report states bilateral disease. A conflict raises an alert, except for the facts in `facts.NO_ALERT` (the Nottingham components: the grade's alert carries the discordance) |
| `within(file)` | a fact one report states with different values, one item per fact and report: `{name, key, entry_id, date, amended, values: [{value, sentence, correction}]}`; `values` holds every statement of the fact in that report in reading order, and `amended` says the report says it was amended. None of the values is picked: `doc:<name>` reads "stated as X and as Y ...; neither is picked" (its `detail.value` is "X or Y") and the report's row in `history` leaves the fact out |
| `history(file)`, `changes(file)` | the dated documents in order; a fact whose value differs from the last earlier document that stated it, `MANY` included (no alert) |
| `missing(file)`, `unclear(file)` | the core facts of the cancer's report (`facts.CORE`, breast only, from MuFFLe++) the rules found no statement of in the file's pathology entries; margins, nodes examined, pT and pN (`facts.RESECTION_ONLY`) only once a report states a resection specimen; a fact only set aside is `unclear`, not missing |
| `search(file, query)` | the sentences holding every word of the query or a synonym (`facts.SYNONYMS`), with the spans found |
| `highlight(text, spans)` | text cut into marked and unmarked runs |
| `agreement(entry, reader)` | the documented facts beside a reader's (a model's); no reader is shipped, so without one it returns `[]` |

Fact names are grouped without regard to case or surrounding spaces. A finding shows the newest
report's spelling; its key keeps the rule set's own name when any report spells it so
(`facts.CANONICAL`), else the first dated report's spelling, so neither a later "grade" nor a
backdated "GRADE" changes `doc:Grade`.

Finding keys: `doc:<name>` (the newest statement), `doc:<name>:within:<entry id>` (one report,
two values or more), `doc:<name>:conflict` (an alert too, at consequence 1, unless the name is
in `NO_ALERT`), `doc:<name>:change:<date>`, `doc:missing:<name>`, `doc:set aside:<name>`. All
are observed.

## What is not here

No OCR and no model in the library (an OCR function and a reader are injected). The precision
MuFFLe++ measured on held-out TCGA reports was measured on its rules, not these, and is not
claimed. Drug names and dates written in a report are not read as facts: treatments have their
own workbench (`tumorkit.drugs`), and a document's date is its entry's date.
