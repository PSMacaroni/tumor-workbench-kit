# The agent safety layer (`tumorkit/agent/`)

What lets a language model write a note about one patient file with every date, value, name and
quote in it looked up in the file, without passing a spending cap and without sending local data
to a service. The kit
ships no vendor client: a model is a small protocol, and a scripted client replays a saved
conversation so tests and the app run offline.

```
 client.complete ──► tool calls ──► tools.call(file, name, args) ──► results (plain JSON, refs)
      ▲    budget.reserve(worst case) before every call; settle after          │
      └──────────────────────── messages ◄───────────────────────────────────────┘
 note text ──► grounding.check ──► sentences whose facts are found kept, the rest withheld
           └─► chain.link     ──► per sentence: the items it cites and their evidence labels
```

## Tools (`tools.py`)

`TOOLS` maps a name to a `Tool(name, description, parameters, fn)`; `parameters` is a JSON
Schema object and `schemas()` lists them in the shape vendors accept (name, description,
parameters). `call(file, name, args)` checks the args against the schema by hand (required,
types, enums, bounds, no unknown arguments) and never raises: an unknown tool, bad args or a
tool that fails on a hand-edited file come back as `{"error": ...}`.

| Tool | Args | Returns |
|---|---|---|
| `profile` | | the profile fields, the file's cancer, kind and number of versions |
| `timeline` | `start`, `end` (optional dates) | active entries in date order with their lane |
| `findings` | `workbench` (optional) | every registered workbench's findings, or one's |
| `alerts` | | every alert with its rule, threshold source, trust and consequence |
| `entry` | `id` | one entry with its details, without a document's text or a stored file |
| `versions` | | every version: when, what arrived or was withdrawn, profile fields set |
| `compare_versions` | `a`, `b` | `timeline.diff` between two versions |
| `search` | `text` | active entries whose name, result or details hold the text, with a snippet |

Each tool reads through the kit's own functions (`timeline.all_findings`, `all_alerts`,
`events`, `diff`), at call time, so a new workbench's findings reach the tools with no change
here and a tool cannot say something the app does not.

Every result has `tool` and `refs`. A ref is an entry id, a finding key, an alert key,
`profile:<field>` or `version:<n>`. Each citable item in a result has its own `ref`, its
`evidence` label (an entry is observed; saved `evidence` reference material is a hypothesis; a
finding or an alert carries its own) and `entry_ids` when it rests on entries.

Results hold derived facts only: no attachment, no document text, no file name (`Entry.source`)
and no author; every string is cut to 300 characters, so a fact's sentence or an evidence
statement fits and a document does not. A `search` snippet (about 120 characters around the
match) can come from a document's text. A result never echoes the model's arguments, so a note
cannot ground a name the model made up by searching for it. An entry of a hand-edited file
whose fields have the wrong types is skipped (`timeline` lists it under `skipped`).

## The spending cap (`budget.py`)

`Budget(path, cap_usd)` keeps a ledger in a SQLite database (standard library). `reserve(worst)`
holds the worst-case cost of one call and raises `OverBudget` if spent plus held plus this would
pass the cap; `settle(token, actual)` swaps the hold for the real cost. `spent()` and
`remaining()` read it. The check and the insert run in one `BEGIN IMMEDIATE` transaction, so two
processes or two `Budget` objects on one path cannot pass the cap together, on Linux and on
Windows. A ledger that cannot be read refuses to spend and is never reset: the database is made
only when the file does not exist, so an emptied or foreign file refuses too. A ledger another
process holds past the 30-second wait is reported busy. A negative, NaN or infinite amount is
refused. Keep the ledger on a local disk, not a network share.

## Grounding (`grounding.py`)

`check(note, results)` gives each sentence `checked`, `supported`, `missing`, `recommends` and
`unpaired`. Deterministic, no model. It looks up what a sentence holds:

- a number with a unit, with that unit (38 ng/mL does not match a 38 U/mL);
- a bare number, as a number with no unit, in a result item (an entry, a finding, an alert)
  that also holds another of the sentence's dates, names, numbers with units or quotes: "grade 3"
  does not pass on a 3 elsewhere in the results, on a 2.6 cm or on a 4 mm;
- a whole number must be the same number (38 and 38.0; 1,200 and 1200); a number written with
  decimals may be rounded, to the precision the note shows (0.04 against a stored 0.0439);
- ISO dates; names (tokens with letters and digits such as ESR1, p.Y537S or pT2, or in capitals
  such as KRAS or CT); quoted values; links;
- a status word (positive, negative, mutant, wild-type, amplified, high, low, present, absent)
  stated of a name or a list of names (HER2-negative, ER positive, ER and HER2 negative, ER/PR
  positive, positive for ER and PR): every name with that word must be found together in one
  string of an observed item, or as a field and its value. Saved reference material (a
  hypothesis) cannot ground a status, and neither can a result that negates it ("HER2 is not
  positive", "non-HER2-positive"). The negation is looked for before the status only: a result
  that takes the status back afterwards ("HER2 positive: not confirmed") is not seen, and still
  grounds it. A status inside a quote is looked up like any other, and whether it is negated
  is decided inside the quote; the quote's words being in the results does not ground it. Each
  status word outside a quote is decided on its own: one stated with no recognised name
  ("margins are positive"), a negated one, and "triple-negative" (it names no marker) withhold
  the sentence (`unpaired`), even when another status in it pairs with a name. So a note should
  state the value, not "high", "low", "positive" or "negative", for anything that is not a gene
  or a marker name the record uses ("Hemoglobin was 12.4 g/dL", not "Hemoglobin was low"); such
  a sentence is withheld, which errs on the safe side. `SYSTEM` says the same to the model.

**What "supported" means:** every date, number with its unit, bare number, name, status, quote
and link in the sentence was found somewhere in the tool results, and no recommending phrase was
found. It does not mean the sentence is true of the current record. Read the entries behind each
sentence.

**What the check cannot see** (each case was run against the code):

- Only a status needs an observed item. A date, a number, a name, a quoted value or a link may
  be found in saved reference material: "Ki-67 was 30%." is supported by a hypothesis item that
  says "Ki-67 above 30% in a cohort".
- Each item is found on its own, not together in one result. A variant held by one item and a
  date held by another support "ESR1 p.Y537S was found on 2026-01-05."
- A quote is grounded by its words alone when the status in it is negated inside the quote,
  names no marker, or says "triple-negative"; reference material can hold those words.
- A negation is a short word list (not, no, never, without, neither, nor, non-) looked for
  before the status, in the same clause. A result that says "HER2 positive was ruled out",
  "absence of HER2 positive staining" or "HER2 positive: not confirmed" still grounds "HER2
  positive".
- It does not know which result is newer. "HER2 positive in 2024, HER2 negative on rebiopsy"
  grounds "The tumor is HER2 positive."
- It does not check direction or relation. "CA 15-3 rose to 38 U/mL" is supported by a result
  that says it fell to 38 U/mL.
- Drug names in lower case and plain prose are not looked up, and neither is the context of a
  bare number beyond the item that holds it. Dates written in words ("10 February 2026") are
  not read as dates; ask the model for ISO dates.
- Recommending language ("should start", "our recommendation", "consider ...", "may be
  considered", "candidate for", "might benefit", "options include") is caught by a list of
  phrases, which a model can phrase around.
- A sentence with nothing to look up is not checked (`checked` False; the app shows it with a
  "not checked" chip).

## The evidence chain (`chain.py`)

`link(note, results)` gives each sentence the items it cites (`refs`, each with its `ref`,
`evidence` and the `tool` that returned it) and the entry ids behind them (`entries`). An item
is linked by the sentence's dates, names, numbers with units, quotes and links; a date alone does
not link every value of that day. The labels are those of what a sentence cites, not a label of
the sentence: the app's chips say so.

## Writing a note (`note.py`)

`write(file, client, budget, *, price, max_steps=8) -> Note`. `price` is dollars per million
(input, output) tokens. Before each call the loop reserves the worst case (the messages and tool
schemas at 2 characters a token, plus `MAX_OUTPUT_TOKENS` of output); it runs the tool calls
through `tools.call`; it stops before a call the cap cannot hold, after `max_steps` calls, when an
answer is not in the protocol's shape or costs more than its worst case, and when a call cannot
be recorded in the ledger (that call counts at its worst case). Tool calls past 8 in one answer
are not run, and a user turn tells the model so. Then a sentence is withheld when
`grounding.check` does not support it, or when it names an evidence label in words (observed,
inference, hypothesis) that what it cites does not carry. `Note` has `text` (the kept sentences,
one a line), `sentences` (grounding plus chain, kept ones only), `withheld` (sentence and why),
`spend_usd`, `steps` and `stopped` (why it stopped early, or "").

**Data rule.** A client has `remote: bool`, True for anything that sends data to a service
(an object without the attribute counts as remote). `write` sends a remote client only files
whose `kind` is `synthetic` or `public`; any other file is refused before any call.

### Adding a client

A client is any object with `remote` and `complete(messages, tools) -> {"text": str,
"tool_calls": [{"name", "args"}], "usage": {"input_tokens", "output_tokens"}}`. `messages` are
`{"role", "content"}`: an assistant turn may carry `tool_calls`, and each call that was run has
one tool turn with its `name`, in order, so a vendor API that pairs results with calls can give
each call an id. A notice from the loop (tool calls past the maximum not run) is a user turn,
never a tool turn. `tools` is `schemas()`. The client translates both to its vendor's format,
caps each reply at `MAX_OUTPUT_TOKENS` (the reserved worst case assumes it) and reports usage; a
reply without usage is charged the worst case. `ScriptedClient(answers)` replays saved answers;
the app's Case note page replays `tumorkit/examples/notes/<file id>.json`, hand-written
conversations on the two synthetic patients, against a throwaway ledger.
