# The agent safety layer (`tumorkit/agent/`)

What lets a language model write a note about one patient file without saying more than the
file holds, without passing a spending cap and without sending local data to a service. The kit
ships no vendor client: a model is a small protocol, and a scripted client replays a saved
conversation so tests and the app run offline.

```
 client.complete ──► tool calls ──► tools.call(file, name, args) ──► results (plain JSON, refs)
      ▲    budget.reserve(worst case) before every call; settle after          │
      └──────────────────────── messages ◄───────────────────────────────────────┘
 note text ──► grounding.check ──► supported sentences kept, the rest withheld with the reason
           └─► chain.link     ──► per sentence: the refs behind it and their evidence labels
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
statement fits and a document does not. A result never echoes the model's arguments, so a note
cannot ground a name the model made up by searching for it.

## The spending cap (`budget.py`)

`Budget(path, cap_usd)` keeps a ledger in a SQLite database (standard library). `reserve(worst)`
holds the worst-case cost of one call and raises `OverBudget` if spent plus held plus this would
pass the cap; `settle(token, actual)` swaps the hold for the real cost. `spent()` and
`remaining()` read it. The check and the insert run in one `BEGIN IMMEDIATE` transaction, so two
processes or two `Budget` objects on one path cannot pass the cap together, on Linux and on
Windows. A ledger that cannot be read refuses to spend and is never reset; a negative, NaN or
infinite amount is refused. Keep the ledger on a local disk, not a network share.

## Grounding (`grounding.py`)

`check(note, results)` gives each sentence `supported`, `missing` and `recommends`. A sentence is
supported when its numbers (at the precision shown, with their unit when it gives one), ISO
dates, names (tokens with letters and digits such as ESR1, p.Y537S or pT2, or in capitals such as
KRAS or CT), quoted values and links all appear in the results, and it has no language that recommends
a treatment ("should start", "we recommend", "is indicated"). Deterministic, no model.

It checks the facts a sentence names, not its prose: a sentence with no number, date, name or
quote passes, and a wrong word ("fell" for "rose") is not caught. Dates written in words
("10 February 2026") are not read as dates; ask the model for ISO dates.

## The evidence chain (`chain.py`)

`link(note, results)` gives each sentence the items it rests on (`refs`, each with its `ref`,
`evidence` and the `tool` that returned it) and the entry ids behind them (`entries`). An item
is linked by the sentence's dates, names, numbers with units and quotes; a date alone does not
link every value of that day.

## Writing a note (`note.py`)

`write(file, client, budget, *, price, max_steps=8) -> Note`. `price` is dollars per million
(input, output) tokens. Before each call the loop reserves the worst case (the messages and tool
schemas at 2 characters a token, plus `MAX_OUTPUT_TOKENS` of output); it runs the tool calls
through `tools.call`; it stops before a call the cap cannot hold, after `max_steps` calls, when an
answer is not in the protocol's shape or costs more than its worst case. Then every sentence
`grounding.check` does not support is withheld. `Note` has `text` (the supported sentences, one a
line), `sentences` (grounding plus chain, supported ones only), `withheld` (sentence and why),
`spend_usd`, `steps` and `stopped` (why it stopped early, or "").

**Data rule.** A client has `remote: bool`, True for anything that sends data to a service
(an object without the attribute counts as remote). `write` refuses a file whose `kind` is
`local` with a remote client, before any call; synthetic and public files may go.

### Adding a client

A client is any object with `remote` and `complete(messages, tools) -> {"text": str,
"tool_calls": [{"name", "args"}], "usage": {"input_tokens", "output_tokens"}}`. `messages` are
`{"role", "content"}` (an assistant turn may carry `tool_calls`, a tool turn its `name`); `tools`
is `schemas()`. The client translates both to its vendor's format, caps each reply at
`MAX_OUTPUT_TOKENS` (the reserved worst case assumes it) and reports usage; a reply without
usage is charged the worst case. `ScriptedClient(answers)` replays saved answers; the app's Case
note page replays `tumorkit/examples/notes/<file id>.json`, hand-written conversations on the
two synthetic patients, against a throwaway ledger.
