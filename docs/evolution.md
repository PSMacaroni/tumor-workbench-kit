# Evolution

The evolution workbench (`tumorkit/workbench/evolution.py`, page `app/views/evolution.py`) reads
a patient file as a history of the tumor:

- **Hypotheses from the literature.** A cited table of resistance routes
  (`tumorkit/workbench/evolution_table.py`), keyed by cancer. A row is raised by a recorded drug
  of its class, an observed change in its genes and the receptor status it needs. Each raised row
  says what its sources observed, in whom, what in this record it rests on, and what would count
  as seeing the event in the record. Labeled **hypothesis**, for clinician review: it never names
  a drug to give or a test to order.
- **Clonal order** of one sample's mutations, and **each variant across samples** with its cancer
  cell fraction. Labeled **model inference**, with assumptions and 95% intervals. Computed only
  when a purity is stated (the sample's own, or the copy-number test's of the same sample and
  date) and the file gives the gene's copies.
- **The rules the view applies** (`constraints()`), each with its sources.

Only breast cancer has a table. A file of any other cancer gets no hypothesis, and the page says
why. Clonal order and cell fractions work for every cancer.

## What it reads

| What | From |
|---|---|
| Treatments, with drugs and classes | `treatment.courses(file)`, then `tumorkit.drugs.classes` for each drug. A brand ("Femara") or a regimen acronym ("AC") reads as it does on the Treatment page |
| Receptor status | the profile's `biomarkers` and the documents workbench's facts (`documents.facts`, `documents.within`, `documents.changes`). Names are read as a form or a report gives them ("ER status", "Estrogen receptor", "HER2/neu", "Hormone receptor": `MARKER_NAMES`). Per marker the latest dated statement is read, and an earlier one that differs is history, said in the note. Statements read together that differ (the same date, or undated, the profile included) settle nothing, and the note names each. A fact one report states with two values is not stated. A group is positive when any member is stated positive, negative when every member is (breast: hormone receptor = ER, PR, or a hormone-receptor statement; HER2 = HER2) |
| Observed changes | every active sequencing entry's variants. A plasma variant counts only where `ctdna.series` calls it detected and informative and in the tumor's picture. A synonymous, intronic (outside the canonical splice site), untranslated or `p.?` change is left out |
| Copy-number events | `genome.landscape`, only calls the file states or 0 copies. A call made by rule from copies and ploidy is an inference, so it does not count as seeing an event. A stated call alerts here unless the Sequencing page's copy-number rule alerts that gene's call (its genes of interest: the breast pathway genes, genes with a sequenced variant, genes of evidence entries) |
| What other pages call, at a change's first detection | Sequencing's "first seen in a later sample" (`sequencing.first_seen_later`, the function that page raises its own alert from), ctDNA's `new` in `ctdna.series` for that draw, and Sequencing's copy-number alert on the file as it stood when the event entered the record (`sequencing.alerts(file.at(file.version_of(entry_id)))` holds `seq:cn:<gene>:<call>`) |
| Setting of a course | before or after the first new site recorded on imaging (`read.new_sites`), and the course's stated intent ("adjuvant") |
| Purity, copies, intervals, cell fractions | `genome.allele_fractions` and `genome.cn_match`: the entry's own purity and copies, else the copy-number test of the same sample on the same date. These call `tumorkit.dna.wilson`, `clonal_range` and `ccf` |
| Plasma calls | `ctdna.series`. A plasma point keeps the ctDNA page's call ("not found (no detection limit stated)" is never shown as "not detected") and its informative flag |
| CIViC items | evidence entries already saved in the file (`genome.civic_items`). Nothing is fetched |

## Alerts: one per observation across the app

A row with drug classes is raised only when a course of one is recorded. Each raised row judges
the file's changes by its own rule (`fits`):

| `fits` | The event | Any other change in the gene |
|---|---|---|
| `"loss"` (RB1, FAT1, PTEN, NF1, ARID1A) | a nonsense, frameshift or canonical splice-site change, by its consequence or its protein form (`*`, `fs`, `c.N+1/+2/-1/-2`), or a stated deep deletion | a line for review |
| a tuple (the ESR1 rows) | a change the sources name; F404 also needs an activating ESR1 change in the file (L536Q, Y537S, Y537N, Y537C, D538G or E380Q), and cis is not read | a line for review |
| `"any"` (TP53) | any change that alters the protein | |
| `"review"` (AKT1, ERBB2, FGFR2 mutation) | none: the abstracts name no change; an FGFR amplification the file states is the FGFR row's event | a line for review |
| `None` (fusion, reversion, receptor conversion, metastatic drivers) | not read from the record; `not_read` says why | the item names the changes in its genes |

An alert is raised only when all of these hold:

1. The observation is the row's event by that rule: a change, or a copy-number call the file
   states.
2. Its first detection in the file (the earliest dated sample holding it; for plasma, detected
   and informative by the ctDNA page) is in a sample taken after a recorded drug of the row's
   class began. A sample on the drug's start day is the baseline. A change first seen before the
   course is not the event: the item says "seen on DATE, before the course began", and the
   summary counts it apart.
3. No other page's own rule calls that first detection: ctDNA's "new" on that draw, Sequencing's
   "first seen in a later sample" for that sample (`sequencing.first_seen_later`), or
   Sequencing's copy-number alert for the gene's call. For copy number the page itself is asked,
   on the file as it stood when the first detection entered the record: the event is
   Sequencing's if and only if `sequencing.alerts(file.at(file.version_of(entry_id)))` holds
   `seq:cn:<gene>:<call>`. If that page starts alerting the gene later (a variant in it is
   sequenced), both alerts stand, and the item says that the Sequencing page also alerts it now.
   A watch-list row alone suppresses nothing; the item names it.

Who alerts a change is decided once, by its first detection. Later calls by other pages never
take evolution's alert away and never give it one. A later rise that ctDNA alerts is another
event, and both alerts may stand, so an alert does not move between pages as versions are added.
What is left for this page is the change first seen after the drug that no other page calls at
its first detection, for example tissue ESR1 Y537S after an aromatase inhibitor, a first plasma
detection that ctDNA calls "detected" (no earlier informative draw), a stated FAT1 deep deletion
after palbociclib, or an FGF3 amplification after letrozole.
The alert is labeled hypothesis, with consequence 2, and its threshold is the literature it
cites. Trust is moderate for evidence from trials, trial cohorts or meta-analyses on a file whose
receptor status meets the row; it is weak otherwise. Every line for review and every hypothesis
stays on the page whether or not an alert is raised.

## Clonal order

`clonal(variants, purity=None)` adapts MuFFLe++ `evolution.clonal`. It assumes each mutation sits
on one copy of its gene and that no mutation is lost or arises twice. The 95% intervals are per
variant, so the two lower bounds the nesting rule adds are each one-sided, not a joint bound.
That two cell fractions whose lower bounds sum past 1 share cells is arithmetic (the pigeonhole
principle), not a cited result. With a purity, each variant's measure is its cancer cell fraction
(`dna.ccf`) at the allele fraction and at its 95% Wilson bounds. Without a purity, the measure is
the lower bound copies × allele fraction. Rules for a pair of variants:

- Overlapping intervals cannot be ordered.
- Lower bounds that sum past 1 mean the two share cells, so they are nested.
- A fraction too high for one mutant copy leaves the nesting open.
- Without a purity, different copy numbers at the two genes break the comparison.

Pairs are compared, and the linear order is written, among the 30 highest variants only. A pair
that leaves room for separate subclones reads "Branching possible". A variant without read
counts or copies is listed in `missing`. `clonal_of(file, entry)` works on one sample and says
what is missing when it cannot compute. It computes only with a purity, the sample's own or that
of the copy-number test of the same sample and date.

## The table (breast)

What was checked, and when:

- MuFFLe++ checked every PMID and DOI against PubMed (NCBI E-utilities) on 2026-10-20.
- The kit's review re-checked 25 of the 37 live against PubMed on 2026-11-17: PMID, DOI, title,
  and each row's claim and numbers. That includes every source behind a row that can raise an
  alert.
- Twelve were carried over from MuFFLe++ without a live recheck: harveyjones2024, waks2020,
  hartmaier2018, lefebvre2016, angus2019, dumay2013, bertheau2013, shah2012, silwalpandit2014,
  yates2015, gerstung2020 and razavi2019. None is behind a row that can alert.
- The test `test_the_stored_pmid_and_doi_pairs_are_pubmeds` checks the stored pairs offline.

Rows were reworded so that they state what each abstract reports. The PADA-1 and SERENA-6 rows
describe the ESR1 event only, without the randomized treatment comparison. A source about another
class or setting than the row's is listed as related context (`context`), shown on the page and
never cited by an alert.

| Row | Raised by | Sources (related context in brackets) |
|---|---|---|
| ESR1 ligand-binding-domain mutation | aromatase inhibitor; HR positive | schiavon2015, fribbens2016, toy2013, robinson2013, bidard2022, bidard2025, razavi2020 |
| New ESR1 mutation (notably Y537S) under fulvestrant | SERD; HR positive | oleary2018 |
| ESR1 F404 mutation in cis with an activating ESR1 mutation | SERD; an observed ESR1 change | kingston2024 |
| RB1 loss-of-function mutation | CDK4/6 inhibitor | oleary2018, condorelli2018, li2018, wander2020, costa2020 |
| FAT1 loss-of-function mutation | CDK4/6 inhibitor | li2018 |
| Activating AKT1 alteration | CDK4/6 inhibitor | wander2020 (pearson2020, bertucci2019) |
| PTEN loss | CDK4/6 or PI3Kα inhibitor | razavi2020, costa2020, juric2015 |
| BRCA1/2 reversion (a secondary mutation restoring the protein) | PARP inhibitor or platinum; an observed BRCA1/2 change | harveyjones2024, waks2020 |
| Activating ERBB2 (HER2) mutation | endocrine therapy | nayar2019, razavi2018 (pearson2020) |
| NF1 loss-of-function mutation | endocrine therapy | pearson2020, razavi2018 (bertucci2019) |
| FGFR pathway alteration (FGFR1, FGFR2 or FGF3 amplification; FGFR2 mutation) | endocrine therapy | mao2020 (wander2020) |
| ESR1 fusion (a rearrangement that loses the ligand-binding domain) | endocrine therapy | hartmaier2018 |
| ARID1A inactivating mutation | endocrine therapy | xu2020 (yates2017) |
| Loss of ER positivity in a metastasis (receptor conversion) | any breast file | schrijver2018, aurilio2014 (wander2020) |
| HER2 status change in a metastasis (gain or loss) | any breast file | schrijver2018, aurilio2014 |
| Drivers mutated more often in metastatic than in early HR-positive, HER2-negative disease | HR positive, HER2 negative | bertucci2019, lefebvre2016, angus2019, yates2017 |
| TP53 mutation: frequent in basal-like and HER2-amplified tumors | an observed TP53 change | dumay2013, bertheau2013, shah2012, silwalpandit2014 |

Held back (`HELD_ROWS`, read by nothing) until its drug class is live in `tumorkit.drugs`. Without
a class to raise it, the row would read as "this drug may not work" for a patient who never had
it:

| Row | Needs | Sources |
|---|---|---|
| PIK3CA mutation in HER2-positive disease: fewer complete responses to HER2-targeted therapy | the class "HER2 antibody" (now in `drugs_data.HELD`); an observed PIK3CA change; HER2 positive | majewski2015, loibl2014 |

The rows are ordered by a fixed rule, not a probability. A recorded treatment of the row's class
counts most, then an observed change, then the receptor status. Ties go to the latest matching
treatment, then to the strength of the evidence.

## Sources

| Key | Paper | PMID | DOI |
|---|---|---|---|
| angus2019 | Angus et al. 2019, Nat Genet | 31570896 | 10.1038/s41588-019-0507-7 |
| aurilio2014 | Aurilio et al. 2014, Eur J Cancer | 24269135 | 10.1016/j.ejca.2013.10.004 |
| bertheau2013 | Bertheau et al. 2013, Breast | 24074787 | 10.1016/j.breast.2013.07.005 |
| bertucci2019 | Bertucci et al. 2019, Nature | 31118521 | 10.1038/s41586-019-1056-z |
| bidard2022 | Bidard et al. 2022 (PADA-1), Lancet Oncol | 36183733 | 10.1016/S1470-2045(22)00555-1 |
| bidard2025 | Bidard et al. 2025 (SERENA-6), N Engl J Med | 40454637 | 10.1056/NEJMoa2502929 |
| condorelli2018 | Condorelli et al. 2018, Ann Oncol | 29236940 | 10.1093/annonc/mdx784 |
| costa2020 | Costa et al. 2020, Cancer Discov | 31594766 | 10.1158/2159-8290.CD-18-0830 |
| dumay2013 | Dumay et al. 2013, Int J Cancer | 22886769 | 10.1002/ijc.27767 |
| fribbens2016 | Fribbens et al. 2016, J Clin Oncol | 27269946 | 10.1200/JCO.2016.67.3061 |
| gerstung2020 | Gerstung et al. 2020, Nature | 32025013 | 10.1038/s41586-019-1907-7 |
| harveyjones2024 | Harvey-Jones et al. 2024, Ann Oncol | 38244928 | 10.1016/j.annonc.2024.01.003 |
| hartmaier2018 | Hartmaier et al. 2018, Ann Oncol | 29360925 | 10.1093/annonc/mdy025 |
| juric2015 | Juric et al. 2015, Nature | 25409150 | 10.1038/nature13948 |
| kingston2024 | Kingston et al. 2024, Cancer Discov | 37982575 | 10.1158/2159-8290.CD-22-1387 |
| lefebvre2016 | Lefebvre et al. 2016, PLoS Med | 28027327 | 10.1371/journal.pmed.1002201 |
| li2018 | Li et al. 2018, Cancer Cell | 30537512 | 10.1016/j.ccell.2018.11.006 |
| loibl2014 | Loibl et al. 2014, J Clin Oncol | 25199759 | 10.1200/JCO.2014.55.7876 |
| majewski2015 | Majewski et al. 2015, J Clin Oncol | 25559818 | 10.1200/JCO.2014.55.2158 |
| mao2020 | Mao et al. 2020, Clin Cancer Res | 32723837 | 10.1158/1078-0432.CCR-19-3958 |
| nayar2019 | Nayar et al. 2019, Nat Genet | 30531871 | 10.1038/s41588-018-0287-5 |
| oleary2018 | O'Leary et al. 2018 (PALOMA-3), Cancer Discov | 30206110 | 10.1158/2159-8290.CD-18-0264 |
| pearson2020 | Pearson et al. 2020, Clin Cancer Res | 31591187 | 10.1158/1078-0432.CCR-18-4044 |
| razavi2018 | Razavi et al. 2018, Cancer Cell | 30205045 | 10.1016/j.ccell.2018.08.008 |
| razavi2019 | Razavi et al. 2019, Nat Med | 31768066 | 10.1038/s41591-019-0652-7 |
| razavi2020 | Razavi et al. 2020, Nat Cancer | 32864625 | 10.1038/s43018-020-0047-1 |
| robinson2013 | Robinson et al. 2013, Nat Genet | 24185510 | 10.1038/ng.2823 |
| schiavon2015 | Schiavon et al. 2015, Sci Transl Med | 26560360 | 10.1126/scitranslmed.aac7551 |
| schrijver2018 | Schrijver et al. 2018, J Natl Cancer Inst | 29315431 | 10.1093/jnci/djx273 |
| shah2012 | Shah et al. 2012, Nature | 22495314 | 10.1038/nature10933 |
| silwalpandit2014 | Silwal-Pandit et al. 2014, Clin Cancer Res | 24803582 | 10.1158/1078-0432.CCR-13-2943 |
| toy2013 | Toy et al. 2013, Nat Genet | 24185512 | 10.1038/ng.2822 |
| waks2020 | Waks et al. 2020, Ann Oncol | 32245699 | 10.1016/j.annonc.2020.02.008 |
| wander2020 | Wander et al. 2020, Cancer Discov | 32404308 | 10.1158/2159-8290.CD-19-1390 |
| xu2020 | Xu et al. 2020, Nat Genet | 31932695 | 10.1038/s41588-019-0554-0 |
| yates2015 | Yates et al. 2015, Nat Med | 26099045 | 10.1038/nm.3886 |
| yates2017 | Yates et al. 2017, Cancer Cell | 28810143 | 10.1016/j.ccell.2017.07.005 |

## Adding a cancer

Add a list of rows under the cancer's name in `TABLE`. Each row needs at least one verified
source and the fields above, and every class it names must be a live class in `tumorkit.drugs`.
Add receptor groups under `RECEPTOR_GROUPS` if the rows need a subtype. A row from a source about
one cancer goes under that cancer only.

## Left out

- Trial lookups and fetching CIViC. CIViC items come from evidence entries already saved in the
  file.
- TCGA receptors, and the precision of MuFFLe++'s document rules on TCGA reports.
- The MuFFLe++ events timeline, which is the kit's `timeline.events`.
- Any regimen, any "switch", and the randomized treatment comparisons of PADA-1 and SERENA-6.

## Limits

- A change held by an undated sample and by a dated sample after the drug is read as first seen
  after the drug, though the undated sample may predate it: an undated sample cannot be placed.
- A profile field has no date of its own. The version that set it says when it was entered, not
  when the status was stated, so it is never ordered against a dated report: a profile status
  that differs from the latest dated report's is a disagreement, and nothing is picked.
