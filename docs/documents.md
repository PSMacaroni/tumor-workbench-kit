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
| `set_aside` | `{name, value, sentence, why}`: a match in a negated or hedged clause, with `why` `negated` or `hedged`; it is not a fact |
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

A match is set aside when a negation stands within 80 characters before it ("no", "not",
"without", "negative for", ...) or after it ("not seen", "absent", ...), or when its clause holds
a hedge ("possible", "suspicious", "?", ...). For breast, HER2 "equivocal" is a result category
(ASCO/CAP, Wolff et al., J Clin Oncol 2018), not a hedge. The window never starts or ends inside
a word, and a negation joined to a word by punctuation ("x(no residual") stays inside it.

The rules run clause by clause: a clause ends at `.`, `!` or `;` followed by a space, at a line
break, or at "but", "however", "although", "except"; a clause longer than 500 characters is cut
at spaces. Whitespace is collapsed before a rule runs, so a 200,000-character report is read in
well under 2 seconds.

## The workbench

| Function | What |
|---|---|
| `facts(file)` | every fact of every active document, in date order |
| `conflicts(file)` | a fact stated with different values in two documents, every statement side by side; facts in `MANY` (tumor size, closest margin, node counts, specimen, laterality, ECOG) may differ by specimen or visit and are left out |
| `history(file)`, `changes(file)` | the dated documents in order; a fact whose value differs from the last earlier document that stated it |
| `missing(file)` | the core facts of the cancer's report (`facts.CORE`, breast only, from MuFFLe++) that no document states |
| `search(file, query)` | the sentences holding every word of the query or a synonym (`facts.SYNONYMS`), with the spans found |
| `highlight(text, spans)` | text cut into marked and unmarked runs |
| `agreement(entry, reader)` | the documented facts beside a reader's (a model's); no reader is shipped, so without one it returns `[]` |

Fact names are grouped without regard to case or surrounding spaces. A finding shows the newest
report's spelling; its key keeps the first dated report's spelling, so a later report spelt
"grade" does not change `doc:Grade`.

Finding keys: `doc:<name>` (the newest statement), `doc:<name>:conflict` (also an alert,
consequence 1), `doc:<name>:change:<date>`, `doc:missing:<name>`. All are observed.

## What is not here

No OCR and no model in the library (an OCR function and a reader are injected). The precision
MuFFLe++ measured on held-out TCGA reports was measured on its rules, not these, and is not
claimed. Drug names and dates written in a report are not read as facts: treatments have their
own workbench (`tumorkit.drugs`), and a document's date is its entry's date.
