# Drug names (`tumorkit.drugs`)

One list of systemic anticancer drugs that every part reads a record's text with: the treatment
workbench (lines of therapy), sequencing and ctDNA (what a tumour was exposed to), evolution and
documents. It names drugs. It never says what a drug is for or how it is given, and finding a name
says only that the record names that drug.

## What the list holds

| | count | where |
|---|---|---|
| generic names (cytotoxics, endocrine, targeted small molecules, antibodies, conjugates, cellular and radioligand therapies, drugs given alongside) | 273 | `drugs_data.GENERIC` |
| drugs given alongside (in the count above) | 34 | `drugs_data.ALONGSIDE` |
| aliases (abbreviations, codes, other spellings, FDA-prefixed names, brand names) | 320 | `drugs_data.ALIASES` |
| regimen acronyms and their variant spellings | 68 | `drugs_data.REGIMENS` |
| classes in use, each with a one-line definition | 44 | `drugs_data.CLASSES`, `DEFINITIONS` |
| classes held back (see below) | 13 | `drugs_data.HELD` |

Names are generic base names, lower case, without a salt ("irinotecan", not "irinotecan
hydrochloride"; a salt word after a name is read and dropped). They were written from the
builder's knowledge of the NCI Thesaurus and NCI Drug Dictionary spellings and are not rechecked
against the Thesaurus one by one. On 2026-11-16 four recent names were looked up on the web:
obecabtagene autoleucel and datopotamab deruxtecan in the NCI Drug Dictionary, afamitresgene
autoleucel and zanidatamab on FDA and drug-reference pages. The module docstring says the same.
The regimens checked on cancer.gov's drug-combination pages are listed beside `REGIMENS`. Nothing
comes from HemOnc (non-commercial terms), ATC/DDD or RxNorm (see `docs/registry.md`).

Brand names are aliases for recognition only: the kit shows the generic name, or the record's own
words, never a brand the record did not use. Liposomal products are drugs of their own, never
read as the plain drug.

- Pegylated liposomal doxorubicin is read from Doxil, Caelyx, PLD, "liposomal doxorubicin",
  "doxorubicin liposomal" and "PEGylated doxorubicin". The kit does not tell the pegylated product
  from the non-pegylated one when a record says only "liposomal".
- Liposomal irinotecan is read from Onivyde, nal-IRI, "irinotecan liposomal" and "nanoliposomal
  irinotecan".
- These are also read past a bracket or a salt word: "Doxorubicin (liposomal)", "(liposomal)
  doxorubicin", "Irinotecan (liposomal)", "Irinotecan hydrochloride liposome".
- For a drug with no liposomal generic in the list, the word liposomal, liposome, pegylated or
  nanoliposomal beside it (past a bracket or a salt word too) keeps the whole phrase in `rest`:
  "Liposomal cytarabine", "Cytarabine (liposomal)" and "Vincristine sulfate liposome" are never
  read as the plain drug.
- "Non" or "non-" just before a formulation word or a liposomal name keeps the whole phrase in
  `rest`: "Non-liposomal doxorubicin" and "Non-pegylated liposomal doxorubicin" read as no drug.

## How text is read: `drugs.read(text, cancer="")`

It returns `agents`, `alongside`, `regimens`, `aliases` and `rest`.

- **Whole words, case-insensitive, longest name first.** "trastuzumab deruxtecan" before
  "trastuzumab", "nab-paclitaxel" before "paclitaxel", "R-CHOP" before "CHOP". A space and a
  hyphen inside a name are the same (every dash a record may write is a hyphen, anywhere in
  the text: en and em dash, figure dash, minus sign, non-breaking hyphen): "Trastuzumab-deruxtecan", "trastuzumab–deruxtecan", "nab paclitaxel", "5 FU" and "R
  CHOP" read as the names they spell. Short and written-out forms are aliases
  ("ado-trastuzumab", "albumin-bound paclitaxel", "paclitaxel protein-bound particles"), so a
  longer name is never read as the shorter drug inside it. "5 FU" with a space is not read after
  week, day, cycle, month, year or visit, before visit, or where its 5 ends a range ("Week 5
  FU visit", "Day 5 FU", "Weeks 1-5 FU" and "D1-5 FU" mean a follow-up).
- **Radioligands** are read with the isotope's number as part of the name, never as a dose:
  "177Lu-PSMA-617", "Lu-177 PSMA-617", "[177Lu]Lu-PSMA-617", "lutetium-177 PSMA-617" and "Lu-PSMA" read
  as lutetium Lu 177 vipivotide tetraxetan; "177Lu-DOTATATE" and "Lu-177 dotatate" as lutetium Lu
  177 dotatate. "Lu-177" with no ligand stays in `rest`.
- **Between two names**, a hyphen, a slash, a plus sign, a comma, "and", "with", "then",
  "followed by" or a dash reads both ("Carboplatin-Paclitaxel", "Rituximab-CHOP").
- **A biologic's FDA suffix** (a hyphen and four letters: "trastuzumab-dkst",
  "fam-trastuzumab deruxtecan-nxki", "pegfilgrastim-jmdb") is part of its name, for the
  antibodies, conjugates and growth factors in `drugs_data.BIOLOGIC`. The FDA prefixes "ado-",
  "fam-" and "ziv-" are aliases. Four letters that begin a name the list holds ("-CHOP",
  "-Bend", "-Cape", "-Carb", "-Pert") are never a suffix: they stay in `rest`. A small molecule
  never has one ("Erlotinib-abcd" leaves "abcd").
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
  setting, chemotherapy or trial word.
  - A stretch ends at `+ / , ; : ( ) [ ]`, a full stop (not the one after Dr, Mr, Mrs, Ms or
    Prof), "and", "plus", "with", "then" or "followed by".
  - An acronym in brackets reads when the bracket itself holds a cycle or schedule word or
    doses ("Breast cancer (AC x4)"), when a chemotherapy word stands before the bracket
    ("Received chemo (AC)"), or when the words before it would let it stand ("Docetaxel (AC)").
    An expansion before the bracket refuses it ("Mean arterial pressure (MAP)",
    "acromioclavicular (AC) joint").
  - An anticancer agent beside the acronym does not stop it. A drug given alongside does not
    either, when a cycle, schedule, setting, chemotherapy or trial word or doses stand there too
    ("AC x4 Neulasta", "Dexamethasone AC x4"); alone with one it does ("Dexamethasone AC").
  - These stop it: a number, a unit, a dose, a route, a dosing frequency (daily, BID, TID, once,
    twice), a course word other than chemotherapy, chemo or regimen ("BEAM radiation", "VAC
    therapy"), and any other word.
  - The numbers right after the acronym are its doses only when there are exactly as many of
    them as the regimen has anticancer agents (AC 2, EC 2, ICE 3, VAC 3, MAP 3, PCV 3), and the
    rest of the stretch still passes: "AC 60/600 mg/m2 q2w x4" and "EC 90/600" read. "ICE 8/10"
    (the CAR-T encephalopathy score), "VAC 125/50", "Patient MAP 120/80 mmHg", "EC 50/50 mix",
    "EC 10/12/2026" and "AC 60 mg/m2" do not. Beside doses the units mg, mg/m2, mg/kg and AUC
    may stand; any other unit refuses.
  - Read: "AC x4", "AC q3w", "EC x 4 cycles", "PCV", "Adjuvant AC", "Control arm AC x4",
    "AC followed by paclitaxel", "dd AC", "dose-dense AC x4", "Rituximab CHOP",
    "Rituximab EPOCH", "Docetaxel AC", "AC x4 Neulasta", "Adjuvant chemotherapy (AC x4)".
  - Not read: "AC 4", "MAP 65", "BP 120/80, MAP 65", "PCV 13", "VAC 125", "EC 50", "Epoch 2",
    "500 mg PO AC", "Capecitabine BID AC" (before meals), "Mean arterial pressure (MAP)",
    "acromioclavicular (AC) joint", "Dr. Beam", "the cap was removed", "She received AC".
  - A refused acronym stays in `rest` as written, with the numbers after it ("MAP 65" leaves
    `["MAP 65"]`, "EC 10/12/2026" leaves `["EC 10/12/2026"]`, "She received AC" leaves `["She
    received AC"]`).
  - The one exception is a prescription's timing, read and dropped. PRN and HS are timing
    wherever their stretch names a drug ("Ondansetron PRN", "Letrozole daily HS"). AC (before
    meals) and PC have other meanings, so they are timing only in a prescription's stretch: one
    that names a drug and holds a dosing frequency, a route, or a dose in mg that is not per
    square metre ("Ondansetron 8 mg PO AC", "Capecitabine BID AC", "Omeprazole 20 mg PO PC").
    Anywhere else they stay in `rest` ("500 mg PO AC", "Dexamethasone AC" and "Pembrolizumab PC
    x4" keep them).
- **Aliases.** No alias in `ALIASES` has fewer than three characters, and none is an ordinary
  word or a common clinical abbreviation.
  - An alias that is also an ordinary abbreviation is in `drugs_data.PARTNERED_ALIASES`. It is
    read only where it is joined to its partner drug by `+`, `/`, a comma, a hyphen or "and",
    and nothing else, and it is guarded as a short acronym is. A number or a score word right
    after it, or after a ":", "=" or "(" that follows it, refuses it ("Nivolumab, IPI: 3",
    "Nivolumab, IPI (high-intermediate)").
  - "ipi" is ipilimumab in "Ipi/nivo", "nivo/ipi", "Ipi-nivo", "Ipi and nivolumab" and
    "Opdivo, ipi". It reads nothing in "IPI score 3", "R-IPI high", "IPI 3, on nivolumab" or
    "Nivolumab (IPI 2)": that is the International Prognostic Index.
  - "LV" is leucovorin in "5FU/LV" and "5-FU + LV", and the left ventricle elsewhere.
- **Drugs given alongside** (`drugs_data.ALONGSIDE`) are never agents, whether written out or
  named by a regimen acronym. They go to `alongside`.
  - The list holds corticosteroids (hydrocortisone and methylprednisolone among them), folinic
    acid, antiemetics, growth factors (G-CSF written as a class, filgrastim, pegfilgrastim,
    tbo-filgrastim, sargramostim), bone agents (denosumab, zoledronic acid, pamidronate,
    ibandronate, clodronate, alendronate), mesna, dexrazoxane, rasburicase, allopurinol,
    diphenhydramine, famotidine, folic acid and B12, with their usual brand names.
  - So "FOLFOX" gives the agents fluorouracil and oxaliplatin, with leucovorin alongside; "VRd"
    gives bortezomib and lenalidomide, with dexamethasone alongside; "R-CHOP" gives rituximab,
    cyclophosphamide, doxorubicin and vincristine, with prednisone alongside.
  - This is how the kit counts them, not what they do. A corticosteroid is part of the treatment
    in myeloma and lymphoma regimens, and the kit still does not count it as an agent, so the
    same regimen written out or as its acronym reads the same drugs (and the treatment workbench
    draws the same lines).
  - A premedication or a bone agent that the list holds never starts a line of therapy. One it
    does not hold is read as an unknown name in `rest`.
  - `classes()` reads the agents and the drugs alongside, so "Denosumab" still gives
    bone-modifying agent.
- **`rest`** is what was not read, as a list of parts as written, one per run of neighbouring
  unread words.
  - "Docetaxel Ramucirumab study drug" gives `["study drug"]`, "Drugx followed by Drugy" gives
    `["Drugx", "Drugy"]`, and a fully read name gives `[]`.
  - Read and dropped: doses and units (times too), schedule, cycle and frequency words and
    shapes (q3w, q3, q3wk, x6, C1-6, C3D1, D1-14), routes (IVPB too), dosage forms, joining
    words, diluents, salts, setting words (adjuvant, first-line), course words (chemotherapy,
    radiotherapy), trial labels ("Arm A", "Arm 2b", "control arm"), supportive-use words
    (premedication, rescue) and the enzyme hyaluronidase ("hyaluronidase human" too).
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
  stands for one generic name. Their generic names, written out, are read. One exception is given
  alongside: Akynzeo reads as netupitant, without the palonosetron it also holds.
- "or" is not read ("Carboplatin or cisplatin" leaves `["or"]`), so a caller sees the choice.
- Acronyms with two meanings (TC, THP, GC, "T" alone), regimens written in numbers (7+3) and
  short abbreviations that clash with words (Pem, Bev, Cap) are left out.
- "EC-T" stays in `rest`: its T is two different drugs in use.
- "R" written straight onto a three-letter acronym ("RCVP") is not read; "R-CVP" and "R CVP" are.
- A corticosteroid named alone is never an agent: a course recorded only as dexamethasone shows
  no drug.
- An acronym that means different drugs in different cancers (TC) is not held.
## Classes

`drugs.classes(text)` gives the classes of the agents and of the drugs given alongside. A
drug may have more than one class (imatinib: BCR-ABL inhibitor and KIT/PDGFRA inhibitor). Each
class has a one-line definition of what the drug acts on, never of what it is for.

Thirteen classes are written but held back in `drugs_data.HELD`: anthracycline, taxane, vinca
alkaloid, alkylating agent, antimetabolite, HER2 antibody, HER2 tyrosine kinase inhibitor, PD-1
inhibitor, PD-L1 inhibitor, antibody-drug conjugate, GnRH agonist, mTOR inhibitor and AKT
inhibitor. Each holds a name the list held before v0.2, and other parts rely on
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