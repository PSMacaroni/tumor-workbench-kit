# Documents

Reports and notes, read into facts with the exact words each came from. Code:
`tumorkit/intake/facts.py` (the rules), `tumorkit/intake/document.py` (the route),
`tumorkit/workbench/documents.py` (the workbench), `app/views/documents.py` (the page).

## What a document entry holds

`document` and `pathology` entries (`tumorkit/model.py`):

| Key | What |
|---|---|
| `text` | the report's text (a PDF's text layer, or an OCR reader's text) |
| `facts` | `{name, value, sentence, field, rule, start, end}`: `name` is the label shown, `field` a stable key (`her2_ihc`), `rule` the rule that matched (`breast/her2_ihc`), `start` and `end` the offsets of the sentence in `text`, end exclusive: `" ".join(text[start:end].split()) == sentence` |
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
| breast | Histologic type; Nottingham score and its three component scores; ER, PR, hormone receptors (status word, `ER+`, `ER/PR positive`, `ER and PR are negative`, `positive for ER and PR`), ER/PR %, ER/PR Allred score; HER2 (status, including `equivocal`), HER2 IHC (0 to 3+, `zero or 1+` kept as the band), HER2 ISH, HER2/CEP17 ratio; Ki-67 (% or low/high as written); laterality (`left breast`); specimen type |

Guards kept from MuFFLe++: a grade must name its system ("grade 3 neutropenia" is not one);
"T Stage: 2" (a form field) is not a stage; "Margins involved by ...:" (a form label) is not a
margin status; a receptor's percentage stops at the next receptor named; a status is never
derived from a percentage or a score; "positive is defined as" is not a result; a HER2 scoring
legend ("Negative 0-1+, Equivocal 2+") is not a result; a HER2 status word its own IHC score
argues against (positive with 0 or 1+, or 2+ unless amplified; negative with 3+) is not read. A
number that can be read two ways ("6,500", "2.3.4") and a range ("ECOG 0-1", "1-10%") are
refused.

Receptors: a "+" attached to the name is a sign whatever follows; a dash attached ("ER-") is a
sign before a separator, the end, a bracket or the next name; a sign standing apart ("ER -",
"PR: -") only before a separator, the end or a bracket holding a percent or a score. A dash used
as a separator ("Estrogen receptor - positive", "HER2 - (see addendum)") is not "negative", and
"+/-" is neither. A line that ends in a dash runs on into the next only when the next starts
with a status word in lower case ("ER-\npositive"). Names joined and
then their values ("ER/PR/HER2: +/+/-", "ER, PR, HER2: positive, positive, negative") are paired
in order; one value goes to every name ("ER/PR positive"); when the counts differ nothing is
read. "Positive for ER and PR" stops at a name followed by its own status ("negative for HER2,
ER positive" is HER2 negative and ER positive). A HER2 status's own IHC score is looked for up
to 120 characters on, into the next sentence.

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
(`facts.CONTEXT`, each row with its reason and scope). In a clause that says addendum, amended,
corrected, revised or in error, the earlier-result row (prior, previous, earlier, original) does
not set the fact aside, so a corrected value is read; every other row applies there too, and
the fact carries `correction: true` as a plain mark. The reader never picks: when one report
states two values of a fact, the workbench shows both ("stated twice with different values in
this report ...; neither is picked", `within`), adds "the report says it was amended: read it"
after a correction word, and leaves the fact out of `changes` for that report. Nothing inside
brackets that name a control is read ("ER (positive control 100%): negative (0%)" is ER negative,
0%), a bound is not a value ("less than 1%", "> 20%", "less than or equal to 10%"), and "favor"
and "if confirmed" are hedges. Bilateral disease is read only from "Laterality: bilateral" or
"bilateral" directly qualifying carcinoma, cancer, tumor, malignancy or disease; a bilateral
procedure or scan says nothing about the disease. A grade followed by an adverse-event word
("grade 3 neutropenia", "grade 3/4 toxicity") is not the tumour's, and a number that is one end
of a range ("10 - 20%", "1 to 10%", "2-3 mm", "ECOG 1/2", "nodes examined: 1,2") gives no fact.

The rules run clause by clause: a clause ends at `.`, `!` or `;` followed by a space, at a line
break, or at "but", "however", "although", "except"; a clause longer than 500 characters is cut
at spaces. Whitespace is collapsed before a rule runs, so a 200,000-character report is read in
well under 2 seconds.

## The workbench

| Function | What |
|---|---|
| `facts(file)` | every fact of every active document, in date order |
| `conflicts(file)` | a fact stated with different values in two documents, every statement side by side; facts in `MANY` (tumor size, closest margin, margins, node counts, specimen, ECOG) may differ by specimen or visit and are left out; laterality is a conflict unless a report states bilateral disease. A conflict raises an alert, except for the facts in `facts.NO_ALERT` (the Nottingham components: the grade's alert carries the discordance) |
| `history(file)`, `changes(file)` | the dated documents in order; a fact whose value differs from the last earlier document that stated it, `MANY` included (no alert) |
| `missing(file)`, `unclear(file)` | the core facts of the cancer's report (`facts.CORE`, breast only, from MuFFLe++) the rules found no statement of in the file's pathology entries; margins, nodes examined, pT and pN (`facts.RESECTION_ONLY`) only once a report states a resection specimen; a fact only set aside is `unclear`, not missing |
| `search(file, query)` | the sentences holding every word of the query or a synonym (`facts.SYNONYMS`), with the spans found |
| `highlight(text, spans)` | text cut into marked and unmarked runs |
| `agreement(entry, reader)` | the documented facts beside a reader's (a model's); no reader is shipped, so without one it returns `[]` |

Fact names are grouped without regard to case or surrounding spaces. A finding shows the newest
report's spelling; its key keeps the rule set's own name when any report spells it so
(`facts.CANONICAL`), else the first dated report's spelling, so neither a later "grade" nor a
backdated "GRADE" changes `doc:Grade`.

Finding keys: `doc:<name>` (the newest statement), `doc:<name>:conflict` (an alert too, at
consequence 1, unless the name is in `NO_ALERT`), `doc:<name>:change:<date>`,
`doc:missing:<name>`, `doc:set aside:<name>`. All are observed.

## What is not here

No OCR and no model in the library (an OCR function and a reader are injected). The precision
MuFFLe++ measured on held-out TCGA reports was measured on its rules, not these, and is not
claimed. Drug names and dates written in a report are not read as facts: treatments have their
own workbench (`tumorkit.drugs`), and a document's date is its entry's date.
