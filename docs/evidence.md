# Evidence lookups

What public sources say about what a file holds, saved inside the file. `tumorkit/evidence/`
asks four public services; each item comes back as an entry of kind `evidence`, so it is
versioned like everything else and can be shown offline. The Evidence workbench
(`tumorkit/workbench/evidence.py`) and its page (`app/views/evidence.py`) show what is saved.

Every item is a lead from the literature: labeled **hypothesis**, for clinician review, never a
recommendation. A listed trial mentions the terms; nothing here says a patient is eligible.
Nothing is ranked beyond each service's own order.

## The sources

| Key | Service | What an item carries | License | What it sends |
|---|---|---|---|---|
| `civic` | CIViC public GraphQL API (civicdb.org) | accepted evidence items: level (A to E), type, significance, direction, disease, the drugs named, the citation (with PMID), a link | CC0 1.0; cite the evidence item | a variant's gene and protein change (`BRAF V600E`) and the file's cancer name (`melanoma`) |
| `trials` | ClinicalTrials.gov API v2 | NCT id, title, phase, status, conditions, interventions, the first 800 characters of the eligibility text, a link | ClinicalTrials.gov terms: free to use with attribution; some records carry third-party copyright | the cancer name, a variant's gene and change, the statuses asked for (`RECRUITING`) |
| `vep` | Ensembl VEP REST (rest.ensembl.org) | consequence and impact on the MANE Select transcript (else the canonical one), SIFT, PolyPhen and AlphaMissense scores as VEP returns them | EMBL-EBI terms of use; cite McLaren et al., Genome Biol 2016, doi:10.1186/s13059-016-0974-4 | a variant's name in HGVS (`BRAF:p.Val600Glu`) |
| `pubmed` | NCBI E-utilities (esearch, then esummary) | title, journal, year, PMID, a link; never an abstract | NCBI/NLM terms for E-utilities | the gene, change and cancer as search words (`BRAF V600E melanoma`) and the tool name `tumorkit`; no email address, no key |

Each module's `ABOUT` dict (`name`, `url`, `license`, `sends`) holds the same facts, and the
workbench's `methods()` lists them on the Methods page. Left out: OncoKB, COSMIC and any source
that needs a key or a license.

## What leaves the machine

`evidence.queries(file)` builds every lookup from each distinct sequenced variant's gene and
change and the file's cancer, and nothing else: never the file's id, title, dates, free text,
facts or attachments. A gene that is not a gene symbol, a change that is not a change, or a
cancer name that is not a plain name is left out, so text typed into a hand-edited file is not
sent. `tests/test_evidence.py` checks this. The page shows each service and exactly what it
will be sent before anything is sent.

`evidence.fetch_json` is the one place that touches the network: `https` only, a
`tumorkit/<version>` User-Agent, no cookies, answers over 5 MB refused, an answer that is not
JSON (an error page, or the bot check NCBI sometimes answers with) refused. PubMed requests are
spaced 0.34 s apart across the process, under NCBI's limit of 3 a second without a key.

## In code

```python
from tumorkit import evidence, intake

result = evidence.collect(file, ("civic", "trials"), cache=evidence.Cache("cache/evidence"))
file, _ = intake.ingest(file, result, "Evidence looked up")   # one new version
```

- A connector (`civic.lookup`, `trials.search`, `vep.effect`, `pubmed.search`) returns a
  `Lookup(items, notes, error)` and never raises: a network error, a timeout, a rate limit, a
  malformed answer come back in `error`; an empty answer is a note.
- Every connector takes `fetch=` (tests pass a fake) and `cache=`. `Cache(folder)` keeps each
  answer as a JSON file named by a hash of the request, with the day it was fetched, so a demo
  runs offline and a service is not asked twice. The cache has no expiry: delete the folder to
  ask again.
- `collect` refuses an item the file already holds (the same source and ref) with the reason
  "already in the file", and a failed lookup with its reason; so a second run adds nothing.
  An item found by two lookups is kept once, filed under the variant.

## What an evidence entry holds

The model's contract (`source`, `ref`, `url`, `statement`, `level`, `about {gene, change,
cancer, drug}`, `fetched`, `license`), plus each source's own fields: CIViC `type`,
`significance`, `direction`, `disease`, `profile`, `citation`; ClinicalTrials.gov `title`,
`phase`, `status`, `conditions`, `interventions`, `eligibility`; VEP `consequence`, `impact`,
`transcript`, `scores`; PubMed `title`, `journal`, `year`. An evidence entry has no date and the
timeline's lanes leave it out. Outside text is cut on the way in (a statement to 600
characters, a title to 300).
