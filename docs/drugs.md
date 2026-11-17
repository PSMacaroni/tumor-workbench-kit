# Drug names (`tumorkit.drugs`)

One list of systemic anticancer drugs that every part reads a record's text with: the treatment
workbench (lines of therapy), sequencing and ctDNA (what a tumour was exposed to), evolution and
documents. It names drugs. It never says what a drug is for or how it is given, and finding a name
says only that the record names that drug.

## What the list holds

| | count | where |
|---|---|---|
| generic names (cytotoxics, endocrine, targeted small molecules, antibodies, conjugates, cellular and radioligand therapies, drugs given alongside) | 262 | `drugs_data.GENERIC` |
| drugs given alongside (in the count above) | 21 | `drugs_data.ALONGSIDE` |
| aliases (abbreviations, codes, other spellings, FDA-prefixed names, brand names) | 269 | `drugs_data.ALIASES` |
| regimen acronyms and their variant spellings | 68 | `drugs_data.REGIMENS` |
| classes in use, each with a one-line definition | 43 | `drugs_data.CLASSES`, `DEFINITIONS` |
| classes held back (see below) | 14 | `drugs_data.HELD` |

Names are generic base names, lower case, without a salt ("irinotecan", not "irinotecan
hydrochloride"; a salt word after a name is read and dropped). They were written from the
builder's knowledge of the NCI Thesaurus and NCI Drug Dictionary spellings and are not rechecked
against the Thesaurus one by one. On 2026-11-16 four recent names were looked up on the web:
obecabtagene autoleucel and datopotamab deruxtecan in the NCI Drug Dictionary, afamitresgene
autoleucel and zanidatamab on FDA and drug-reference pages. The module docstring says the same.
The regimens checked on cancer.gov's drug-combination pages are listed beside `REGIMENS`. Nothing
comes from HemOnc (non-commercial terms), ATC/DDD or RxNorm (see `docs/registry.md`).

Brand names are aliases for recognition only: the kit shows the generic name, or the record's own
words, never a brand the record did not use. Liposomal products are drugs of their own
(pegylated liposomal doxorubicin with Doxil and Caelyx, liposomal irinotecan with Onivyde), never
read as the plain drug.

## How text is read: `drugs.read(text, cancer="")`

It returns `agents`, `alongside`, `regimens`, `aliases` and `rest`.

- **Whole words, case-insensitive, longest name first.** "trastuzumab deruxtecan" before
  "trastuzumab", "nab-paclitaxel" before "paclitaxel", "R-CHOP" before "CHOP". A space and a
  hyphen inside a name are the same: "Trastuzumab-deruxtecan", "nab paclitaxel", "5 FU" and "R
  CHOP" read as the names they spell. Short and written-out forms are aliases
  ("ado-trastuzumab", "albumin-bound paclitaxel", "paclitaxel protein-bound particles"), so a
  longer name is never read as the shorter drug inside it.
- **Between two names**, a hyphen, a slash, a plus sign, a comma, "and", "with", "then",
  "followed by" or an en or em dash reads both ("Carboplatin-Paclitaxel", "Rituximab-CHOP").
- **A biologic's FDA suffix** (a hyphen and four letters: "trastuzumab-dkst",
  "fam-trastuzumab deruxtecan-nxki", "pegfilgrastim-jmdb") is part of its name, for the
  antibodies, conjugates and growth factors in `drugs_data.BIOLOGIC`. The FDA prefixes "ado-",
  "fam-" and "ziv-" are aliases. Four letters that are themselves a name the list holds
  ("-CHOP") are not a suffix. A small molecule never has one ("Erlotinib-abcd" leaves "abcd").
- **Regimens** read as their components in the regimen's own order, the order of the letters
  (FOLFOX is FOL-F-OX; cancer.gov lists it in that order).
  - A regimen of four letters or more may carry a number written onto it: "FOLFOX6",
    "R-CHOP21", "R-CHOP-14", "mFOLFOX-6".
  - Variants with their own spelling are their own rows: mFOLFOX, mFOLFOX6, ddAC, XELOX,
    FEC100, DA-EPOCH-R, EPOCH-R.
  - "R", "R-" or "R " before a regimen adds rituximab ("R-DHAP", "R GDP"); "R" written straight
    onto it counts only before an acronym of four letters or more ("RCHOP"), so "rice" and "rec"
    stay words. "D-" or "Dara-" adds daratumumab ("D-VRd", "Dara-VRd").
- **Short acronyms are guarded.** An acronym of three letters or fewer (AC, EC, MAP, ICE, TIP,
  VAC, VRd, BR, GDP), or one that is an ordinary word (CHOP, EPOCH, BEAM), is read only when it is
  the whole of its stretch of text, or when everything else in the stretch is a schedule, cycle,
  setting, course or trial word.
  - A stretch ends at `+ / , ; : ( ) [ ]`, a full stop, "and", "plus", "with", "then" or
    "followed by".
  - A number, a unit, a dose or a route beside the acronym stops it, and so does another drug in
    the same stretch unless only a hyphen stands between them.
  - Read: "AC x4", "AC q3w", "EC x 4 cycles", "PCV", "Adjuvant AC", "Control arm AC x4",
    "AC followed by paclitaxel".
  - Not read: "MAP 65", "BP 120/80, MAP 65", "PCV 13", "VAC 125", "EC 50", "Epoch 2",
    "500 mg PO AC" (before meals), "Ondansetron 8 mg PO AC", "the cap was removed",
    "She received AC".
  - Where the guard refuses AC, the word is read as a prescription's timing (before meals), as
    are PC, HS and PRN: "Ondansetron 8 mg PO AC" reads ondansetron alongside and leaves nothing.
    Another refused acronym stays in `rest` ("MAP 65" leaves `["MAP"]`).
  - No alias has fewer than three characters and none is an ordinary word or a common clinical
    abbreviation. "ipi" was removed for the International Prognostic Index ("IPI score 3",
    "R-IPI").
- **Drugs given alongside** (`drugs_data.ALONGSIDE`: corticosteroids, folinic acid, antiemetics,
  growth factors, mesna, dexrazoxane, rasburicase, allopurinol, folic acid and B12, the usual
  premedications) are never agents, whether written out or named by a regimen acronym. They go
  to `alongside`.
  - So "FOLFOX" gives the agents fluorouracil and oxaliplatin, with leucovorin alongside; "VRd"
    gives bortezomib and lenalidomide, with dexamethasone alongside; "R-CHOP" gives rituximab,
    cyclophosphamide, doxorubicin and vincristine, with prednisone alongside.
  - This is how the kit counts them, not what they do. A corticosteroid is part of the treatment
    in myeloma and lymphoma regimens, and the kit still does not count it as an agent, so the
    same regimen written out or as its acronym reads the same drugs (and the treatment workbench
    draws the same lines). A premedication never starts a line of therapy.
  - Bone agents (denosumab, zoledronic acid) stay agents: the list held them before v0.2, and
    other parts rely on `agents("denosumab") == ["denosumab"]`.
- **`rest`** is what was not read, as a list of parts as written, one per run of neighbouring
  unread words.
  - "Docetaxel Ramucirumab study drug" gives `["study drug"]`, "Drugx followed by Drugy" gives
    `["Drugx", "Drugy"]`, and a fully read name gives `[]`.
  - Read and dropped: doses and units (times too), schedule and cycle words and shapes (q3w, q3,
    q3wk, x6, C1-6, C3D1, D1-14), routes (IVPB too), dosage forms, joining words, diluents,
    salts, setting words (adjuvant, first-line), course words (chemotherapy, radiotherapy),
    trial labels ("Arm A", "Arm 2b", "control arm"), supportive-use words (premedication,
    rescue) and the enzyme hyaluronidase ("hyaluronidase human" too).
  - Each word and shape has its reason in `drugs_data.NOT_DRUG_WORDS`, `NOT_DRUG_SHAPES` and
    `NOT_DRUG_PAIRS`; they started as the treatment workbench's lists.
- **Lone letters** stay unread unless the next word explains them: a single c, d, q or x before
  a number is a schedule ("x 6", "q 3 weeks", "D 1, 8", "C 3"), and "arm" before one letter, or a
  number with an optional letter, is a trial arm's label. "AC then T" reads AC and leaves
  `["T"]`: T is paclitaxel in AC-T but docetaxel in TCH, so it is no alias.
- **Kept in `rest`, never dropped as a dose:** an unknown drug code (a digit or two, a hyphen and
  letters that are not a unit, as in "9-ab") and a regimen written in numbers ("7+3", whose drugs
  vary), so a caller can tell an induction from "100 mg".

## Limits

- Two names the list does not hold, written with no separator between them ("Drugx Drugy"), come
  back as one part of `rest`.
- Combination products with one brand name (Phesgo, Lonsurf, Opdualag) are not aliases: an alias
  stands for one generic name. Their generic names, written out, are read.
- "or" is not read ("Carboplatin or cisplatin" leaves `["or"]`), so a caller sees the choice.
- Acronyms with two meanings (TC, THP, GC, "T" alone), regimens written in numbers (7+3) and
  short abbreviations that clash with words (Pem, Bev, Cap) are left out.
- "R" written straight onto a three-letter acronym ("RCVP") is not read; "R-CVP" and "R CVP" are.
- "ipi" is not an alias, so "Ipi/nivo" reads nivolumab and leaves `["Ipi"]`.
- Two drugs named in one stretch keep a short acronym beside them unread ("Rituximab CHOP" with a
  space leaves `["CHOP"]`); a hyphen or a separator between them reads both.

## Classes

`drugs.classes(text)` gives the classes of the agents named (a drug given alongside adds none). A
drug may have more than one class (imatinib: BCR-ABL inhibitor and KIT/PDGFRA inhibitor). Each
class has a one-line definition of what the drug acts on, never of what it is for.

Fourteen classes are written but held back in `drugs_data.HELD`: anthracycline, taxane, vinca
alkaloid, alkylating agent, antimetabolite, HER2 antibody, HER2 tyrosine kinase inhibitor, PD-1
inhibitor, PD-L1 inhibitor, antibody-drug conjugate, GnRH agonist, mTOR inhibitor, AKT inhibitor
and bone-modifying agent. Each holds a name the list held before v0.2, and other parts rely on
that name's `classes()` result staying as it was (doxorubicin, paclitaxel and pembrolizumab had no
class). Moving a row into `CLASSES` is the lead's call.

`ENDOCRINE` is keyed by cancer: breast holds aromatase inhibitor, SERM and SERD (Burstein et al.,
ASCO 2021). Another cancer has no row until a source for it is added.

## Adding a drug, an alias or a regimen

- A generic name goes in the right tuple in `drugs_data.py`: lower case, base name, spelled as
  the NCI Thesaurus spells it. A drug given alongside the agents goes in `ALONGSIDE`.
- An alias goes in `ALIASES`.
- A regimen goes in `REGIMENS`, its components in the order of its letters; if it is an ordinary
  word, add it to `WORD_REGIMENS` too.

`tests/test_drugs.py` checks that:

- no name sits under two generics, and no two names differ only by a space or a hyphen;
- no alias is another drug's generic name or shorter than three characters;
- every regimen's components and every class member are in the list.

Say in the comment beside the data what you checked and where.
