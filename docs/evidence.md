# Evidence lookups

What public sources say about what a file holds, saved inside the file. `tumorkit/evidence/`
asks four public services; each item comes back as an entry of kind `evidence`, so it is
versioned like everything else and can be shown offline. The Evidence workbench
(`tumorkit/workbench/evidence.py`) and its page (`app/views/evidence.py`) show what is saved.

Everything here is for clinician review, never a recommendation. An item from CIViC, the trials
registry or PubMed is a lead from the literature, labeled **hypothesis**. A predicted effect
from Ensembl VEP is another model's prediction, labeled **model inference**, and carries each
predictor's own call and score (SIFT, PolyPhen, AlphaMissense) as its uncertainty. A listed
trial mentions the terms; nothing here says a patient is eligible. Nothing is ranked beyond
each service's own order.

## The sources

| Key | Service | Label | What an item carries | License | What it sends |
|---|---|---|---|---|---|
| `civic` | CIViC public GraphQL API (civicdb.org) | hypothesis | accepted evidence items: level (A to E) and its meaning, type, significance, direction, the item's own molecular profile and disease, how that profile relates to the variant asked for, the drugs named, the citation (with PMID), a link | CC0 1.0; cite the evidence item | a variant's gene and protein change (`BRAF V600E`) and the file's cancer name (`melanoma`) |
| `trials` | ClinicalTrials.gov API v2 | hypothesis | NCT id, title, phase, status, the trial's own conditions, interventions, the first 800 characters of the eligibility text, a link, and the date the registry last processed its data | ClinicalTrials.gov terms: free to use with attribution, showing the date its data were processed; some records carry third-party copyright | the cancer as a condition (a site gets " cancer" added: `breast` is sent as `breast cancer`; a name that already names a tumor type, such as `melanoma` or `acute myeloid leukemia`, is sent as it is), a variant's gene and change, the statuses asked for (`RECRUITING`); then one request for the date of the registry's data |
| `vep` | Ensembl VEP REST (rest.ensembl.org) | model inference | consequence and impact on the MANE Select transcript (else the canonical one), SIFT, PolyPhen and AlphaMissense calls and scores as VEP returns them; no link (VEP has no page per variant), the request kept instead | EMBL-EBI terms of use; cite McLaren et al., Genome Biol 2016, doi:10.1186/s13059-016-0974-4 | a variant's name in HGVS (`BRAF:p.Val600Glu`) |
| `pubmed` | NCBI E-utilities (esearch, then esummary) | hypothesis | title, journal, year, PMID, a link; never an abstract | NCBI/NLM terms for E-utilities | the gene, change and cancer as search words (`BRAF V600E melanoma`) and the tool name `tumorkit`; no email address, no key |

Each module's `ABOUT` dict (`name`, `url`, `license`, `sends`) holds the same facts, and the
workbench's `methods()` lists them on the Methods page. Left out: OncoKB, COSMIC and any source
that needs a key or a license.

### What a CIViC item is about

CIViC's schema describes both filters the kit uses as substring filters: "Substring filtering
on molecular profile name" and "Substring filtering on disease name" (read 2026-11-16). So an
answer for `BRAF V600E` in `melanoma` can hold compound profiles (`BRAF V600E AND BRAF
Amplification`) and any disease whose name holds `melanoma`. Each item therefore keeps its own
`profile` and `disease`, and `match` says how its profile relates to the one asked for: `this
variant`, `compound profile` (the variant is one part of it), `another profile`, `a profile of
the gene` (only a gene was asked for), or `profile not given` (CIViC gave the item no profile
name). The finding text and the page's row say so.

## What leaves the machine

`evidence.queries(file)` builds every lookup from each distinct sequenced variant's gene and
change and the file's cancer, and nothing else: never the file's id, title, dates, free text,
facts, attachments or version timestamps. Before a term is sent its **shape** is checked:

- a gene must have the shape of a gene symbol: an upper-case letter, then upper-case letters and
  digits, an optional `orf` part (`C9orf72`) and an optional hyphenated part (`HLA-A`), at most
  20 characters, and no run of five or more digits;
- a change must have the shape of an HGVS change built from real amino-acid codes and real edit
  types: a protein change (`p.V600E`, `V600E`, `p.Val600Glu`, `p.R213*`, `p.E746_A750del`,
  `p.E746_A750delinsQ`, `p.K103Nfs*5`, `p.K103Nfs*?`) or a `c.`, `g.` or `n.` change (`c.35G>A`,
  `c.1234+1G>A`, `c.-14G>A`, `c.5266dupC`). A position starts with 1 to 9; a protein, `c.` or
  `n.` position has at most 6 digits, a `g.` position at most 9;
- the cancer name is the file's own cancer field, any lower-case words (letters, spaces,
  hyphens, apostrophes, at most 60 characters). It is sent as typed, and shown in the Sends
  column.

Spaces around a gene or a change are stripped first; the stripped value is what is checked,
shown and sent. Anything else is left out. **These are checks on shape, not a name check.**
They stop text that is not shaped like a gene symbol, a change or a cancer name: lower-case
words in a gene, spaces, newlines, URL characters, email addresses, paths, over-long strings, a
run of five digits in a gene (`MRN-123456`, `ID12345678`), and dates, ids, postcodes and phone
numbers in a change when they are not written in a change's shape (`Nov2026`, `M1234567`,
`K1A0B1`, `c.1-800-555-0199`, `c.20260203A>G`). They do not stop an upper-case word or id that
happens to be shaped like a gene symbol: `SMITH`, `PT-0001` or `NOV2026` in a gene field
passes, and an id or a date written in a change's shape (`M123456K`, `g.20260203del`) passes
too. What protects the person there is the page: it shows every value it would send, service
by service, in the Sends column before anything is sent. The Sends column is the last guard.

Some real changes are refused as well, so a lookup can be missed: a bare frameshift with no stop
(`p.K103fs`), the legacy stop written `X` (`p.R213X`), a start loss with an unknown consequence
(`p.M1?`), a stop-codon extension (`p.*342Qext*5`), exon-level text (`exon 19 deletion`),
fusions (`EML4-ALK`) and copy-number words (`amplification`). A variant written that way gets
no lookup, and the page lists it under the changes that were not sent. `tests/test_evidence.py` runs `collect` with all four sources and a recording fake
and checks that none of the file's identifying text appears in any address, body or argument.

`evidence.fetch_json` is the one place that touches the network: `https` only, redirects
followed only to `https`, a `tumorkit/<version>` User-Agent, no cookies, answers over 5 MB
refused, an answer that is not JSON (an error page, or the bot check NCBI sometimes answers with)
refused. PubMed requests are spaced 0.34 s apart across the process, under NCBI's limit of 3 a
second without a key.

## In code

```python
from tumorkit import evidence, intake

result = evidence.collect(file, ("civic", "trials"), cache=evidence.Cache("cache/evidence"))
file, _ = intake.ingest(file, result, "Evidence looked up")   # one new version
```

- A connector (`civic.lookup`, `trials.search`, `vep.effect`, `pubmed.search`) returns a
  `Lookup(items, notes, error)` and never raises: a network error, a timeout, a rate limit, a
  malformed answer come back in `error`; an empty answer is a note. `collect` also turns any
  exception a connector raises into a refusal.
- Every connector takes `fetch=` (tests pass a fake) and `cache=`. `Cache(folder)` keeps each
  answer as a JSON file named by a hash of the request, with the day it was fetched, so a demo
  runs offline and a service is not asked twice. Only an answer of the right shape that is not
  empty is kept, so a refusal, a wrong answer or an empty list is asked again next time.
  `Cache(folder, refresh=True)` asks the services again and keeps their new answers (the page's
  "Look up again"). There is no expiry. A trial search and the date of the registry's data
  asked with it are cached together, so a search answered from the cache shows the date it was
  fetched with.
- `collect` refuses, each with its reason: an item the file already holds (the same source and
  ref), one withdrawn from the file earlier ("withdrawn earlier, not added again"), a lookup
  that failed, and the lookups not started once a run has used `budget` seconds (60, a
  placeholder, not measured). An item found by two lookups is kept once, filed under the
  variant. Its notes say what each service did ("CIViC: 3 asked, 2 answered, 1 failed, 5 items
  found"), and one note says so when no service answered at all.

## What an evidence entry holds

The model's contract (`source`, `ref`, `url`, `statement`, `level`, `about {gene, change,
cancer, drug}`, `fetched`, `license`), plus each source's own fields: CIViC `type`,
`significance`, `direction`, `disease`, `profile`, `match`, `citation`; ClinicalTrials.gov
`title`, `phase`, `status`, `conditions`, `interventions`, `eligibility`, `data_timestamp`; VEP
`consequence`, `impact`, `transcript`, `scores`, `request`; PubMed `title`, `journal`, `year`. An
evidence entry has no date and the timeline's lanes leave it out. Outside text is cut on the way
in (a statement to 600 characters, a title to 300).
