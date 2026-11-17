# Drug names (`tumorkit.drugs`)

One list of systemic anticancer drugs that every part reads a record's text with: the treatment
workbench (lines of therapy), sequencing and ctDNA (what a tumour was exposed to), evolution and
documents. It names drugs. It never says what a drug is for or how it is given, and finding a name
says only that the record names that drug.

## What the list holds

| | count | where |
|---|---|---|
| generic names (cytotoxics, endocrine, targeted small molecules, antibodies, conjugates, cellular and radioligand therapies, supportive drugs) | 259 | `drugs_data.GENERIC` |
| supportive drugs (in the count above) | 20 | `drugs_data.SUPPORTIVE` |
| aliases (abbreviations, codes, FDA-prefixed names, brand names) | 251 | `drugs_data.ALIASES` |
| regimen acronyms | 53 | `drugs_data.REGIMENS` |
| classes in use, each with a one-line definition | 44 | `drugs_data.CLASSES`, `DEFINITIONS` |
| classes held back (see below) | 14 | `drugs_data.HELD` |

Names are generic base names, lower case, without a salt ("irinotecan", not "irinotecan
hydrochloride"; a salt word after a name is read and dropped). They were written from the NCI
Thesaurus and NCI Drug Dictionary spellings; a few recent ones were looked up there, the rest are
not rechecked against the Thesaurus. Regimens checked on cancer.gov's drug-combination pages are
listed beside `REGIMENS`. Nothing comes from HemOnc (non-commercial terms), ATC/DDD or RxNorm
(see `docs/registry.md`).

Brand names are aliases for recognition only: the kit shows the generic name, or the record's own
words, never a brand the record did not use.

## How text is read: `drugs.read(text, cancer="")`

It returns `agents`, `supportive`, `regimens`, `aliases` and `rest`.

- **Whole words, case-insensitive, longest name first.** "trastuzumab deruxtecan" before
  "trastuzumab", "nab-paclitaxel" before "paclitaxel", "R-CHOP" before "CHOP".
- **Hyphens.** A hyphen inside a name stays ("nab-paclitaxel", "ado-trastuzumab emtansine",
  "5-FU", "AC-T"). A hyphen between two names reads both ("Carboplatin-Paclitaxel",
  "Rituximab-CHOP"); so do a slash, a plus sign, a comma, "and", "with", "then" and en or em
  dashes.
- **A biologic's FDA suffix** (a hyphen and four letters: "trastuzumab-dkst",
  "fam-trastuzumab deruxtecan-nxki", "pegfilgrastim-jmdb") is part of its name, for the
  antibodies, conjugates and growth factors in `drugs_data.BIOLOGIC`. The FDA prefixes "ado-",
  "fam-" and "ziv-" are aliases. Four letters that are themselves a name the list holds
  ("-CHOP") are not a suffix. A small molecule never has one ("Erlotinib-abcd" leaves "abcd").
- **Regimens** read as their components in the regimen's own order, the order of the letters:
  FOLFOX is FOL-F-OX, so `["leucovorin", "fluorouracil", "oxaliplatin"]` (cancer.gov lists it in
  that order). Variants with their own spelling are their own rows (mFOLFOX6, ddAC, XELOX);
  "FOLFOX-6" reads as FOLFOX and the "6" as a schedule fragment.
- **Guarded acronyms.** An acronym of three letters or fewer (AC, EC, MAP, ICE, TIP, VAC, VRd), or
  one that is an ordinary word (CHOP, EPOCH), is read only where no word of two letters or more is
  left unread in its stretch of text (between `+ / , ; : ( ) [ ]` or a full stop). "AC x4",
  "Adjuvant AC, then paclitaxel" and "Control arm AC x4" read AC; "CT of the chest", "act now",
  "the cap was removed", "chop the onions" and "She received AC" do not. No alias has fewer than
  three characters and none is an ordinary word.
- **Supportive drugs** (leucovorin, corticosteroids, antiemetics, growth factors, mesna,
  dexrazoxane, folic acid and B12) named on their own go to `supportive`, not `agents`, so a
  premedication never starts a line of therapy. A regimen acronym that names one (FOLFOX's
  leucovorin, CHOP's prednisone, VRd's dexamethasone) counts it as an agent: the regimen says it
  is part of the treatment. The cost: a myeloma course written out ("Bortezomib + lenalidomide +
  dexamethasone") puts dexamethasone under `supportive`.
- **`rest`** is what was not read, as a list of parts as written, one per run of neighbouring
  unread words: "Docetaxel Ramucirumab study drug" gives `["study drug"]`, "Drugx followed by
  Drugy" gives `["Drugx", "Drugy"]`, a fully read name gives `[]`. Read and dropped: doses and
  units, schedule words and shapes (q3w, q3, x6, C1-6, C3D1, D1-14), routes, dosage forms,
  joining words, diluents, salts, setting words (adjuvant, first-line), course words
  (chemotherapy, radiotherapy), trial labels ("Arm A", "Arm 2b", "control arm") and the enzyme
  hyaluronidase. Each word and shape has its reason in `drugs_data.NOT_DRUG_WORDS` and
  `NOT_DRUG_SHAPES`; they started as the treatment workbench's lists.
- **Lone letters** stay unread unless the next word explains them: a single c, d, q or x before
  a number is a schedule ("x 6", "q 3 weeks", "D 1, 8"), and "arm" before one letter or a number
  with an optional letter is a trial arm's label. "AC then T" reads AC and leaves `["T"]`: T is
  paclitaxel in AC-T but docetaxel in TCH, so it is no alias.
- An unknown drug code (a digit or two, a hyphen, letters that are not a unit: "9-ab") is kept in
  `rest`, not dropped as a dose.

## Limits

- Two names the list does not hold, written with no separator between them ("Drugx Drugy"), come
  back as one part of `rest`.
- Combination products with one brand name (Phesgo, Lonsurf, Opdualag) are not aliases: an alias
  stands for one generic name. Their generic names, written out, are read.
- "or" is not read ("Carboplatin or cisplatin" leaves `["or"]`), so a caller sees the choice.
- A word that only names a regimen in one cancer, or an acronym with two meanings (TC, THP, GC,
  "T" alone), is left out.

## Classes

`drugs.classes(text)` gives the classes of the agents named. A drug may have more than one class
(imatinib: BCR-ABL inhibitor and KIT/PDGFRA inhibitor). Each class has a one-line definition of
what the drug acts on.

Fourteen classes are written but held back in `drugs_data.HELD` (anthracycline, taxane, vinca
alkaloid, alkylating agent, antimetabolite, HER2 antibody, HER2 tyrosine kinase inhibitor, PD-1
inhibitor, PD-L1 inhibitor, antibody-drug conjugate, GnRH agonist, mTOR inhibitor, AKT inhibitor,
bone-modifying agent): each holds a name the list held before v0.2, whose `classes()` result
other parts rely on staying as it was (doxorubicin, paclitaxel and pembrolizumab had no class).
Moving a row into `CLASSES` is the lead's call.

`ENDOCRINE` is keyed by cancer: breast holds aromatase inhibitor, SERM and SERD (Burstein et al.,
ASCO 2021). Another cancer has no row until a source for it is added.

## Adding a drug, an alias or a regimen

Add the generic name to the right tuple in `drugs_data.py` (lower case, base name, spelled as the
NCI Thesaurus spells it), an alias to `ALIASES`, a regimen to `REGIMENS` with its components in
the order of its letters. `tests/test_drugs.py` checks that no name sits under two generics, that
no alias is another drug's generic name or shorter than three characters, and that every
regimen's components and every class member are in the list. Say in the comment beside the data
what you checked and where.
