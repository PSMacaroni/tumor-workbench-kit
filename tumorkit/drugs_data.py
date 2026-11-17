"""The drug list as plain literals: generic names, aliases, classes, regimen acronyms and the
words a course name holds that are not drug names. ``tumorkit.drugs`` reads them; what was checked
against which source is said in its docstring and in docs/drugs.md.

Names are lower case and written without a salt ("irinotecan", not "irinotecan hydrochloride").
Nothing here says what a drug is for or how it is given.
"""

from __future__ import annotations

# the generic names, by kind (the kinds are for reading this file; the code joins them)
_CYTOTOXIC = (
    # held before v0.2 (MuFFLe++ workbench/documents.DRUGS)
    "doxorubicin", "epirubicin", "cyclophosphamide", "paclitaxel", "nab-paclitaxel", "docetaxel",
    "carboplatin", "cisplatin", "capecitabine", "gemcitabine", "eribulin", "vinorelbine",
    "methotrexate", "fluorouracil",
    # added in v0.2
    "oxaliplatin", "irinotecan", "topotecan", "etoposide", "daunorubicin", "idarubicin",
    "mitoxantrone", "bleomycin", "dactinomycin", "mitomycin", "cabazitaxel", "vincristine",
    "vinblastine", "ixabepilone", "ifosfamide", "bendamustine", "chlorambucil", "melphalan",
    "busulfan", "carmustine", "lomustine", "temozolomide", "dacarbazine", "procarbazine",
    "thiotepa", "streptozocin", "trabectedin", "lurbinectedin", "pemetrexed", "pralatrexate",
    "cytarabine", "azacitidine", "decitabine", "fludarabine", "cladribine", "clofarabine",
    "nelarabine", "mercaptopurine", "thioguanine", "hydroxyurea", "trifluridine", "tipiracil",
    "arsenic trioxide", "tretinoin", "pegaspargase",
    # liposomal products are drugs of their own, never read as the plain drug
    "pegylated liposomal doxorubicin", "liposomal irinotecan",
)
# drugs given alongside the anticancer agents. This is how the kit counts them, not what they
# do: a corticosteroid is part of the treatment in myeloma and lymphoma regimens, and the kit
# still never counts one as an agent, whether it is written out or named by a regimen acronym
# (the FOL of FOLFOX, the P of CHOP, the d of VRd), so a regimen written two ways reads the same
# and a premedication never starts a line of therapy. See docs/drugs.md.
ALONGSIDE = (
    "leucovorin", "levoleucovorin", "prednisone", "prednisolone", "dexamethasone",
    "methylprednisolone", "ondansetron", "granisetron", "palonosetron", "aprepitant",
    "fosaprepitant", "filgrastim", "pegfilgrastim", "mesna", "dexrazoxane", "rasburicase",
    "allopurinol", "diphenhydramine", "famotidine", "folic acid", "cyanocobalamin",
    "denosumab", "zoledronic acid", "pamidronate", "ibandronate", "clodronate", "alendronate",
    "hydrocortisone", "sargramostim", "tbo-filgrastim", "netupitant", "omeprazole",
    "pantoprazole",
    # a class written as a drug ("G-CSF"): which growth factor the record does not say
    "granulocyte colony-stimulating factor",
)
_ENDOCRINE = (
    "letrozole", "anastrozole", "exemestane", "tamoxifen", "toremifene", "fulvestrant",
    "elacestrant", "camizestrant", "imlunestrant", "giredestrant", "goserelin", "leuprolide",
    "triptorelin", "degarelix", "relugolix", "bicalutamide", "enzalutamide", "apalutamide",
    "darolutamide", "abiraterone", "octreotide", "lanreotide",
)
_SMALL_MOLECULE = (
    "palbociclib", "ribociclib", "abemaciclib", "alpelisib", "inavolisib", "taselisib",
    "capivasertib", "everolimus", "temsirolimus", "olaparib", "talazoparib", "niraparib",
    "rucaparib", "veliparib", "lapatinib", "neratinib", "tucatinib", "erlotinib", "gefitinib",
    "afatinib", "dacomitinib", "osimertinib", "lazertinib", "crizotinib", "ceritinib",
    "alectinib", "brigatinib", "lorlatinib", "entrectinib", "larotrectinib", "repotrectinib",
    "selpercatinib", "pralsetinib", "capmatinib", "tepotinib", "sotorasib", "adagrasib",
    "vemurafenib", "dabrafenib", "encorafenib", "trametinib", "cobimetinib", "binimetinib",
    "selumetinib", "sorafenib", "sunitinib", "pazopanib", "axitinib", "cabozantinib",
    "lenvatinib", "regorafenib", "vandetanib", "tivozanib", "fruquintinib", "erdafitinib",
    "pemigatinib", "futibatinib", "ivosidenib", "enasidenib", "vorasidenib", "midostaurin",
    "gilteritinib", "quizartinib", "imatinib", "dasatinib", "nilotinib", "bosutinib",
    "ponatinib", "asciminib", "ibrutinib", "acalabrutinib", "zanubrutinib", "pirtobrutinib",
    "venetoclax", "idelalisib", "ruxolitinib", "bortezomib", "carfilzomib", "ixazomib",
    "thalidomide", "lenalidomide", "pomalidomide", "vismodegib", "sonidegib", "tazemetostat",
    "avapritinib", "ripretinib", "selinexor", "belzutifan", "revumenib",
)
_ANTIBODY = (
    "trastuzumab", "pertuzumab", "pembrolizumab", "atezolizumab",
    "margetuximab", "zanidatamab", "cetuximab", "panitumumab", "amivantamab", "bevacizumab",
    "ramucirumab", "aflibercept", "rituximab", "obinutuzumab", "ofatumumab", "daratumumab",
    "isatuximab", "elotuzumab", "nivolumab", "cemiplimab", "dostarlimab", "retifanlimab",
    "toripalimab", "tislelizumab", "durvalumab", "avelumab", "ipilimumab", "tremelimumab",
    "relatlimab", "dinutuximab", "blinatumomab", "teclistamab", "elranatamab", "talquetamab",
    "tarlatamab", "glofitamab", "epcoritamab", "mosunetuzumab", "tebentafusp",
)
_CONJUGATE = (
    "trastuzumab deruxtecan", "trastuzumab emtansine", "sacituzumab govitecan",
    "datopotamab deruxtecan", "enfortumab vedotin", "tisotumab vedotin",
    "mirvetuximab soravtansine", "brentuximab vedotin", "polatuzumab vedotin",
    "inotuzumab ozogamicin", "gemtuzumab ozogamicin", "loncastuximab tesirine",
    "belantamab mafodotin",
)
_CELLULAR_AND_RADIOLIGAND = (
    "tisagenlecleucel", "axicabtagene ciloleucel", "lisocabtagene maraleucel",
    "brexucabtagene autoleucel", "idecabtagene vicleucel", "ciltacabtagene autoleucel",
    "obecabtagene autoleucel", "lifileucel", "afamitresgene autoleucel",
    "talimogene laherparepvec", "sipuleucel-t", "lutetium lu 177 dotatate",
    "lutetium lu 177 vipivotide tetraxetan", "radium ra 223 dichloride",
)

GENERIC = (_CYTOTOXIC + ALONGSIDE + _ENDOCRINE + _SMALL_MOLECULE + _ANTIBODY + _CONJUGATE
           + _CELLULAR_AND_RADIOLIGAND)

# alias (lower case) -> the generic name it is read as. Brand names are for recognition only;
# the kit never shows one the record did not use. No alias has fewer than three characters and
# none is an ordinary word (no "gem", "cape", "cis", "dex").
ALIASES = {
    # abbreviations and codes in clinical use
    "5-fu": "fluorouracil", "5fu": "fluorouracil", "t-dm1": "trastuzumab emtansine",
    "t-dxd": "trastuzumab deruxtecan", "ara-c": "cytarabine", "6-mp": "mercaptopurine",
    "6-tg": "thioguanine", "vp-16": "etoposide", "cpt-11": "irinotecan", "mtx": "methotrexate",
    "atra": "tretinoin", "cddp": "cisplatin", "ccnu": "lomustine", "bcnu": "carmustine",
    "dtic": "dacarbazine", "tmz": "temozolomide", "carbo": "carboplatin", "oxali": "oxaliplatin",
    "pembro": "pembrolizumab", "nivo": "nivolumab", "atezo": "atezolizumab",
    "durva": "durvalumab", "folinic acid": "leucovorin", "calcium folinate": "leucovorin",
    "zoledronate": "zoledronic acid", "radium-223": "radium ra 223 dichloride",
    "tdm1": "trastuzumab emtansine", "tdxd": "trastuzumab deruxtecan",
    "mitomycin c": "mitomycin",
    # other spellings (British and international names)
    "leuprorelin": "leuprolide", "busulphan": "busulfan", "tioguanine": "thioguanine",
    # nab-paclitaxel written out (a space for its hyphen is read by drugs.py)
    "protein-bound paclitaxel": "nab-paclitaxel", "albumin-bound paclitaxel": "nab-paclitaxel",
    "paclitaxel protein-bound": "nab-paclitaxel",
    "paclitaxel protein-bound particles": "nab-paclitaxel",
    "paclitaxel albumin-bound": "nab-paclitaxel",
    # the liposomal products
    "doxil": "pegylated liposomal doxorubicin", "caelyx": "pegylated liposomal doxorubicin",
    "doxorubicin hydrochloride liposome": "pegylated liposomal doxorubicin",
    "onivyde": "liposomal irinotecan", "irinotecan liposome": "liposomal irinotecan",
    "nal-iri": "liposomal irinotecan", "irinotecan liposomal": "liposomal irinotecan",
    "nanoliposomal irinotecan": "liposomal irinotecan",
    # a record that says only "liposomal" is read as the pegylated product: the kit does not
    # tell the two apart
    "liposomal doxorubicin": "pegylated liposomal doxorubicin",
    "doxorubicin liposomal": "pegylated liposomal doxorubicin",
    "doxorubicin liposome": "pegylated liposomal doxorubicin",
    "pegylated doxorubicin": "pegylated liposomal doxorubicin",
    "pld": "pegylated liposomal doxorubicin",
    # the FDA's prefixed names, whole and short (a four-letter suffix after a biologic is read by
    # drugs.py)
    "ado-trastuzumab emtansine": "trastuzumab emtansine",
    "fam-trastuzumab deruxtecan": "trastuzumab deruxtecan", "ziv-aflibercept": "aflibercept",
    "ado-trastuzumab": "trastuzumab emtansine", "fam-trastuzumab": "trastuzumab deruxtecan",
    # brand names: cytotoxics and drugs given in regimens
    "adriamycin": "doxorubicin", "ellence": "epirubicin", "cytoxan": "cyclophosphamide",
    "taxol": "paclitaxel", "abraxane": "nab-paclitaxel", "taxotere": "docetaxel",
    "jevtana": "cabazitaxel", "paraplatin": "carboplatin", "platinol": "cisplatin",
    "eloxatin": "oxaliplatin", "xeloda": "capecitabine", "gemzar": "gemcitabine",
    "halaven": "eribulin", "navelbine": "vinorelbine", "oncovin": "vincristine",
    "ixempra": "ixabepilone", "alimta": "pemetrexed", "folotyn": "pralatrexate",
    "camptosar": "irinotecan", "hycamtin": "topotecan", "cosmegen": "dactinomycin",
    "ifex": "ifosfamide", "treanda": "bendamustine", "bendeka": "bendamustine",
    "leukeran": "chlorambucil", "alkeran": "melphalan", "gleostine": "lomustine",
    "temodar": "temozolomide", "yondelis": "trabectedin", "zepzelca": "lurbinectedin",
    "vidaza": "azacitidine", "dacogen": "decitabine", "fludara": "fludarabine",
    "hydrea": "hydroxyurea", "trisenox": "arsenic trioxide", "oncaspar": "pegaspargase",
    "decadron": "dexamethasone", "zofran": "ondansetron", "emend": "aprepitant",
    "neupogen": "filgrastim", "neulasta": "pegfilgrastim", "vitamin b12": "cyanocobalamin",
    "benadryl": "diphenhydramine", "pepcid": "famotidine", "solu-medrol": "methylprednisolone",
    "medrol": "methylprednisolone", "solu-cortef": "hydrocortisone", "cortef": "hydrocortisone",
    "g-csf": "granulocyte colony-stimulating factor",
    "gcsf": "granulocyte colony-stimulating factor", "udenyca": "pegfilgrastim",
    "fulphila": "pegfilgrastim", "zarxio": "filgrastim", "granix": "tbo-filgrastim",
    "leukine": "sargramostim", "aloxi": "palonosetron", "kytril": "granisetron",
    # Akynzeo is netupitant with palonosetron; an alias names one drug, so it reads netupitant
    "akynzeo": "netupitant", "fusilev": "levoleucovorin", "khapzory": "levoleucovorin",
    "zinecard": "dexrazoxane", "elitek": "rasburicase", "zyloprim": "allopurinol",
    "mesnex": "mesna", "reclast": "zoledronic acid", "wyost": "denosumab",
    "fosamax": "alendronate", "bonefos": "clodronate", "prilosec": "omeprazole",
    "protonix": "pantoprazole",
    # brand names: endocrine
    "femara": "letrozole", "arimidex": "anastrozole", "aromasin": "exemestane",
    "nolvadex": "tamoxifen", "fareston": "toremifene", "faslodex": "fulvestrant",
    "orserdu": "elacestrant", "zoladex": "goserelin", "lupron": "leuprolide",
    "eligard": "leuprolide", "trelstar": "triptorelin", "firmagon": "degarelix",
    "orgovyx": "relugolix", "casodex": "bicalutamide", "xtandi": "enzalutamide",
    "erleada": "apalutamide", "nubeqa": "darolutamide", "zytiga": "abiraterone",
    "sandostatin": "octreotide", "somatuline": "lanreotide",
    # brand names: small molecules
    "ibrance": "palbociclib", "kisqali": "ribociclib", "verzenio": "abemaciclib",
    "piqray": "alpelisib", "itovebi": "inavolisib", "truqap": "capivasertib",
    "afinitor": "everolimus", "torisel": "temsirolimus", "lynparza": "olaparib",
    "talzenna": "talazoparib", "zejula": "niraparib", "rubraca": "rucaparib",
    "tykerb": "lapatinib", "nerlynx": "neratinib", "tukysa": "tucatinib", "tarceva": "erlotinib",
    "iressa": "gefitinib", "gilotrif": "afatinib", "vizimpro": "dacomitinib",
    "tagrisso": "osimertinib", "lazcluze": "lazertinib", "xalkori": "crizotinib",
    "zykadia": "ceritinib", "alecensa": "alectinib", "alunbrig": "brigatinib",
    "lorbrena": "lorlatinib", "rozlytrek": "entrectinib", "vitrakvi": "larotrectinib",
    "augtyro": "repotrectinib", "retevmo": "selpercatinib", "gavreto": "pralsetinib",
    "tabrecta": "capmatinib", "tepmetko": "tepotinib", "lumakras": "sotorasib",
    "krazati": "adagrasib", "zelboraf": "vemurafenib", "tafinlar": "dabrafenib",
    "braftovi": "encorafenib", "mekinist": "trametinib", "cotellic": "cobimetinib",
    "mektovi": "binimetinib", "koselugo": "selumetinib", "nexavar": "sorafenib",
    "sutent": "sunitinib", "votrient": "pazopanib", "inlyta": "axitinib",
    "cabometyx": "cabozantinib", "cometriq": "cabozantinib", "lenvima": "lenvatinib",
    "stivarga": "regorafenib", "caprelsa": "vandetanib", "fotivda": "tivozanib",
    "fruzaqla": "fruquintinib", "balversa": "erdafitinib", "pemazyre": "pemigatinib",
    "lytgobi": "futibatinib", "tibsovo": "ivosidenib", "idhifa": "enasidenib",
    "voranigo": "vorasidenib", "rydapt": "midostaurin", "xospata": "gilteritinib",
    "vanflyta": "quizartinib", "gleevec": "imatinib", "glivec": "imatinib",
    "sprycel": "dasatinib", "tasigna": "nilotinib", "bosulif": "bosutinib",
    "iclusig": "ponatinib", "scemblix": "asciminib", "imbruvica": "ibrutinib",
    "calquence": "acalabrutinib", "brukinsa": "zanubrutinib", "jaypirca": "pirtobrutinib",
    "venclexta": "venetoclax", "zydelig": "idelalisib", "jakafi": "ruxolitinib",
    "velcade": "bortezomib", "kyprolis": "carfilzomib", "ninlaro": "ixazomib",
    "thalomid": "thalidomide", "revlimid": "lenalidomide", "pomalyst": "pomalidomide",
    "erivedge": "vismodegib", "odomzo": "sonidegib", "tazverik": "tazemetostat",
    "ayvakit": "avapritinib", "qinlock": "ripretinib", "xpovio": "selinexor",
    "welireg": "belzutifan", "revuforj": "revumenib",
    # brand names: antibodies and conjugates
    "herceptin": "trastuzumab", "perjeta": "pertuzumab", "margenza": "margetuximab",
    "ziihera": "zanidatamab", "erbitux": "cetuximab", "vectibix": "panitumumab",
    "rybrevant": "amivantamab", "avastin": "bevacizumab", "cyramza": "ramucirumab",
    "zaltrap": "aflibercept", "rituxan": "rituximab", "mabthera": "rituximab",
    "gazyva": "obinutuzumab", "arzerra": "ofatumumab", "darzalex": "daratumumab",
    "sarclisa": "isatuximab", "empliciti": "elotuzumab", "keytruda": "pembrolizumab",
    "opdivo": "nivolumab", "libtayo": "cemiplimab", "jemperli": "dostarlimab",
    "zynyz": "retifanlimab", "loqtorzi": "toripalimab", "tevimbra": "tislelizumab",
    "tecentriq": "atezolizumab", "imfinzi": "durvalumab", "bavencio": "avelumab",
    "yervoy": "ipilimumab", "imjudo": "tremelimumab", "xgeva": "denosumab",
    "prolia": "denosumab", "zometa": "zoledronic acid", "aredia": "pamidronate",
    "boniva": "ibandronate", "pamidronic acid": "pamidronate", "ibandronic acid": "ibandronate",
    "unituxin": "dinutuximab",
    "blincyto": "blinatumomab", "tecvayli": "teclistamab", "elrexfio": "elranatamab",
    "talvey": "talquetamab", "imdelltra": "tarlatamab", "columvi": "glofitamab",
    "epkinly": "epcoritamab", "lunsumio": "mosunetuzumab", "kimmtrak": "tebentafusp",
    "enhertu": "trastuzumab deruxtecan", "kadcyla": "trastuzumab emtansine",
    "trodelvy": "sacituzumab govitecan", "datroway": "datopotamab deruxtecan",
    "padcev": "enfortumab vedotin", "tivdak": "tisotumab vedotin",
    "elahere": "mirvetuximab soravtansine", "adcetris": "brentuximab vedotin",
    "polivy": "polatuzumab vedotin", "besponsa": "inotuzumab ozogamicin",
    "mylotarg": "gemtuzumab ozogamicin", "zynlonta": "loncastuximab tesirine",
    "blenrep": "belantamab mafodotin",
    # brand names: cellular therapies and radiopharmaceuticals
    "kymriah": "tisagenlecleucel", "yescarta": "axicabtagene ciloleucel",
    "breyanzi": "lisocabtagene maraleucel", "tecartus": "brexucabtagene autoleucel",
    "abecma": "idecabtagene vicleucel", "carvykti": "ciltacabtagene autoleucel",
    "aucatzyl": "obecabtagene autoleucel", "amtagvi": "lifileucel",
    "tecelra": "afamitresgene autoleucel", "imlygic": "talimogene laherparepvec",
    "provenge": "sipuleucel-t", "lutathera": "lutetium lu 177 dotatate",
    "pluvicto": "lutetium lu 177 vipivotide tetraxetan", "xofigo": "radium ra 223 dichloride",
    # the radioligands as records write them: the isotope's number with its letters is part of
    # the name, never a dose ("[177Lu]" is read as "177Lu-"); "Lu-177" with no ligand is no drug
    **dict.fromkeys(("177lu-psma-617", "lu-177 psma-617", "177lu-lu-psma-617",
                     "lutetium-177 psma-617", "lu-psma-617", "lu-psma", "177lu-psma"),
                    "lutetium lu 177 vipivotide tetraxetan"),
    **dict.fromkeys(("177lu-dotatate", "lu-177 dotatate", "177lu-lu-dotatate",
                     "lutetium-177 dotatate", "lu-dotatate"), "lutetium lu 177 dotatate"),
}

# acronym, as usually written -> its components in the regimen's own order (the order of the
# letters: FOLFOX is FOL-F-OX, leucovorin first). Checked on cancer.gov's drug-combination pages
# (2026-11-16): AC, AC-T, CAF, CMF, FEC, TAC, FOLFOX, FOLFIRI, FOLFIRINOX, CAPOX, XELIRI, R-CHOP,
# FU-LV (named on cancer.gov's colorectal page; its components are the builder's reading),
# CVP, EPOCH, BEACOPP, ABVD, BEP, MVAC, PCV, VAC, ICE, R-ICE. The rest are not rechecked there.
REGIMENS = {
    "FOLFOX": ("leucovorin", "fluorouracil", "oxaliplatin"),
    "mFOLFOX": ("leucovorin", "fluorouracil", "oxaliplatin"),
    "mFOLFOX6": ("leucovorin", "fluorouracil", "oxaliplatin"),
    "NALIRIFOX": ("liposomal irinotecan", "fluorouracil", "leucovorin", "oxaliplatin"),
    "FU-LV": ("fluorouracil", "leucovorin"),
    "5-FU/LV": ("fluorouracil", "leucovorin"),
    "FOLFIRI": ("leucovorin", "fluorouracil", "irinotecan"),
    "FOLFIRINOX": ("leucovorin", "fluorouracil", "irinotecan", "oxaliplatin"),
    "mFOLFIRINOX": ("leucovorin", "fluorouracil", "irinotecan", "oxaliplatin"),
    "FOLFOXIRI": ("leucovorin", "fluorouracil", "oxaliplatin", "irinotecan"),
    "CAPOX": ("capecitabine", "oxaliplatin"),
    "XELOX": ("capecitabine", "oxaliplatin"),
    "CAPEOX": ("capecitabine", "oxaliplatin"),
    "XELIRI": ("capecitabine", "irinotecan"),
    "FLOT": ("fluorouracil", "leucovorin", "oxaliplatin", "docetaxel"),
    "ECF": ("epirubicin", "cisplatin", "fluorouracil"),
    "ECX": ("epirubicin", "cisplatin", "capecitabine"),
    "EOX": ("epirubicin", "oxaliplatin", "capecitabine"),
    "DCF": ("docetaxel", "cisplatin", "fluorouracil"),
    "GEMOX": ("gemcitabine", "oxaliplatin"),
    "AC": ("doxorubicin", "cyclophosphamide"),
    "ddAC": ("doxorubicin", "cyclophosphamide"),
    "AC-T": ("doxorubicin", "cyclophosphamide", "paclitaxel"),
    "EC": ("epirubicin", "cyclophosphamide"),
    "CMF": ("cyclophosphamide", "methotrexate", "fluorouracil"),
    "FEC": ("fluorouracil", "epirubicin", "cyclophosphamide"),
    "FEC100": ("fluorouracil", "epirubicin", "cyclophosphamide"),
    "FAC": ("fluorouracil", "doxorubicin", "cyclophosphamide"),
    "CAF": ("cyclophosphamide", "doxorubicin", "fluorouracil"),
    "TAC": ("docetaxel", "doxorubicin", "cyclophosphamide"),
    "TCH": ("docetaxel", "carboplatin", "trastuzumab"),
    "TCHP": ("docetaxel", "carboplatin", "trastuzumab", "pertuzumab"),
    "CHOP": ("cyclophosphamide", "doxorubicin", "vincristine", "prednisone"),
    "R-CHOP": ("rituximab", "cyclophosphamide", "doxorubicin", "vincristine", "prednisone"),
    "CVP": ("cyclophosphamide", "vincristine", "prednisone"),
    "R-CVP": ("rituximab", "cyclophosphamide", "vincristine", "prednisone"),
    "EPOCH": ("etoposide", "prednisone", "vincristine", "cyclophosphamide", "doxorubicin"),
    "R-EPOCH": ("rituximab", "etoposide", "prednisone", "vincristine", "cyclophosphamide",
                "doxorubicin"),
    "EPOCH-R": ("etoposide", "prednisone", "vincristine", "cyclophosphamide", "doxorubicin",
                "rituximab"),
    "DA-EPOCH": ("etoposide", "prednisone", "vincristine", "cyclophosphamide", "doxorubicin"),
    "DA-EPOCH-R": ("etoposide", "prednisone", "vincristine", "cyclophosphamide",
                   "doxorubicin", "rituximab"),
    "DA-R-EPOCH": ("rituximab", "etoposide", "prednisone", "vincristine", "cyclophosphamide",
                   "doxorubicin"),
    "CHOEP": ("cyclophosphamide", "doxorubicin", "vincristine", "etoposide", "prednisone"),
    "BR": ("bendamustine", "rituximab"),
    "GDP": ("gemcitabine", "dexamethasone", "cisplatin"),
    "ESHAP": ("etoposide", "methylprednisolone", "cytarabine", "cisplatin"),
    "BEAM": ("carmustine", "etoposide", "cytarabine", "melphalan"),
    "FLAG-IDA": ("fludarabine", "cytarabine", "filgrastim", "idarubicin"),
    "TPF": ("docetaxel", "cisplatin", "fluorouracil"),
    "VCD": ("bortezomib", "cyclophosphamide", "dexamethasone"),
    "ABVD": ("doxorubicin", "bleomycin", "vinblastine", "dacarbazine"),
    "BEACOPP": ("bleomycin", "etoposide", "doxorubicin", "cyclophosphamide", "vincristine",
                "procarbazine", "prednisone"),
    "BEP": ("bleomycin", "etoposide", "cisplatin"),
    "ICE": ("ifosfamide", "carboplatin", "etoposide"),
    "R-ICE": ("rituximab", "ifosfamide", "carboplatin", "etoposide"),
    "DHAP": ("dexamethasone", "cytarabine", "cisplatin"),
    "FCR": ("fludarabine", "cyclophosphamide", "rituximab"),
    "VRd": ("bortezomib", "lenalidomide", "dexamethasone"),
    "RVd": ("lenalidomide", "bortezomib", "dexamethasone"),
    "KRd": ("carfilzomib", "lenalidomide", "dexamethasone"),
    "DRd": ("daratumumab", "lenalidomide", "dexamethasone"),
    "CyBorD": ("cyclophosphamide", "bortezomib", "dexamethasone"),
    "MVAC": ("methotrexate", "vinblastine", "doxorubicin", "cisplatin"),
    "ddMVAC": ("methotrexate", "vinblastine", "doxorubicin", "cisplatin"),
    "MAP": ("methotrexate", "doxorubicin", "cisplatin"),
    "VAC": ("vincristine", "dactinomycin", "cyclophosphamide"),
    "PCV": ("procarbazine", "lomustine", "vincristine"),
    "TIP": ("paclitaxel", "ifosfamide", "cisplatin"),
}
# acronyms that are also ordinary words; with every acronym of three letters or fewer they are
# read only where nothing else in their stretch of text is left unread (see drugs.py)
WORD_REGIMENS = ("chop", "epoch", "beam")
# what stands before a regimen acronym for a drug added to it: R-DHAP, RCHOP, D-VRd, Dara-VRd
# (drugs.py reads "R" written straight onto the acronym only before acronyms of four letters
# or more, so "rice" and "rec" stay words)
REGIMEN_PREFIXES = {"r": "rituximab", "d": "daratumumab", "dara": "daratumumab"}
# names that may carry the FDA's four-letter suffix (trastuzumab-dkst, bevacizumab-awwb)
BIOLOGIC = _ANTIBODY + _CONJUGATE + ("filgrastim", "pegfilgrastim", "denosumab", "sargramostim")

# class -> one-line definition. A class names what a drug acts on, never what it is for.
DEFINITIONS = {
    "aromatase inhibitor": "blocks aromatase, the enzyme that makes estrogens from androgens",
    "SERM": "selective estrogen receptor modulator: blocks the estrogen receptor in some tissues",
    "SERD": "selective estrogen receptor degrader: blocks the estrogen receptor and breaks it down",
    "CDK4/6 inhibitor": "blocks the cyclin-dependent kinases 4 and 6",
    "PI3Kα inhibitor": "blocks the alpha isoform of phosphatidylinositol 3-kinase",
    "PARP inhibitor": "blocks poly (ADP-ribose) polymerase, an enzyme of DNA repair",
    "platinum": "a platinum compound that cross-links DNA",
    "EGFR tyrosine kinase inhibitor": "a small molecule whose main target is the EGFR (HER1) "
                                      "kinase; dual HER2/EGFR inhibitors are not grouped here",
    "EGFR antibody": "an antibody that binds EGFR (amivantamab binds EGFR and MET)",
    "ALK inhibitor": "a small molecule that blocks the ALK kinase",
    "TRK inhibitor": "a small molecule that blocks the TRK kinases encoded by NTRK1-3",
    "RET inhibitor": "a small molecule that blocks the RET kinase selectively",
    "MET inhibitor": "a small molecule that blocks the MET kinase selectively",
    "KRAS G12C inhibitor": "binds the KRAS protein with the G12C change and holds it inactive",
    "BRAF inhibitor": "a small molecule that blocks the BRAF kinase",
    "MEK inhibitor": "a small molecule that blocks the MEK1 and MEK2 kinases",
    "FGFR inhibitor": "a small molecule that blocks the FGFR kinases",
    "IDH inhibitor": "blocks a mutant isocitrate dehydrogenase (IDH1 or IDH2)",
    "FLT3 inhibitor": "a small molecule that blocks the FLT3 kinase",
    "BCR-ABL inhibitor": "a small molecule that blocks the ABL kinase of the BCR-ABL fusion",
    "KIT/PDGFRA inhibitor": "a small molecule that blocks the KIT or PDGFRA kinase",
    "BTK inhibitor": "a small molecule that blocks Bruton's tyrosine kinase",
    "BCL-2 inhibitor": "binds BCL-2, a protein that keeps cells from dying",
    "VEGFR tyrosine kinase inhibitor": "a small molecule that blocks the VEGF receptor kinases, "
                                       "often with other kinases",
    "VEGF pathway antibody or trap": "an antibody or fusion protein that binds VEGF or a VEGF "
                                     "receptor",
    "proteasome inhibitor": "blocks the proteasome, which breaks down proteins in the cell",
    "immunomodulatory drug": "a thalidomide analogue that acts through the protein cereblon",
    "CD20 antibody": "an antibody that binds CD20 on B cells",
    "CD38 antibody": "an antibody that binds CD38",
    "CTLA-4 inhibitor": "an antibody that blocks the immune checkpoint CTLA-4",
    "LAG-3 inhibitor": "an antibody that blocks the immune checkpoint LAG-3",
    "T-cell engager": "a bispecific protein that binds CD3 on T cells and a target on other cells",
    "CAR T-cell therapy": "the patient's T cells given a chimeric antigen receptor",
    "radiopharmaceutical": "a radioactive drug carried to its target by a ligand or its "
                           "chemistry",
    "androgen receptor inhibitor": "binds the androgen receptor and blocks it",
    "CYP17 inhibitor": "blocks CYP17, an enzyme that makes androgens",
    "GnRH antagonist": "blocks the receptor of gonadotropin-releasing hormone",
    "somatostatin analogue": "a long-acting form of the hormone somatostatin",
    "hypomethylating agent": "a nucleoside analogue that lowers DNA methylation",
    "hedgehog inhibitor": "blocks Smoothened in the hedgehog pathway",
    "topoisomerase I inhibitor": "a camptothecin that blocks topoisomerase I",
    "reduced folate": "a folate (folinic acid) that needs no dihydrofolate reductase to act",
    "corticosteroid": "a glucocorticoid",
    # held back: see HELD
    "anthracycline": "an anthracycline antibiotic that binds DNA and blocks topoisomerase II",
    "taxane": "binds microtubules and keeps them from coming apart",
    "vinca alkaloid": "binds tubulin and keeps microtubules from forming",
    "alkylating agent": "adds alkyl groups to DNA",
    "antimetabolite": "a look-alike of a nucleoside or a folate that blocks making DNA",
    "HER2 antibody": "an antibody that binds HER2",
    "HER2 tyrosine kinase inhibitor": "a small molecule that blocks the HER2 kinase",
    "PD-1 inhibitor": "an antibody that blocks the immune checkpoint PD-1",
    "PD-L1 inhibitor": "an antibody that blocks PD-L1, the ligand of PD-1",
    "antibody-drug conjugate": "an antibody joined to a cytotoxic payload",
    "GnRH agonist": "an analogue of gonadotropin-releasing hormone that shuts down its receptor",
    "mTOR inhibitor": "blocks the kinase mTOR",
    "AKT inhibitor": "blocks the AKT kinases",
    "bone-modifying agent": "slows the breakdown of bone (a bisphosphonate or a RANKL antibody)",
}

# class -> members, read by drugs.classes(). The first seven rows are the classes held before
# v0.2; a name held then keeps exactly the classes it had (tests/test_drugs.py pins them).
CLASSES = {
    "aromatase inhibitor": ("letrozole", "anastrozole", "exemestane"),
    "SERM": ("tamoxifen", "toremifene"),
    "SERD": ("fulvestrant", "elacestrant", "camizestrant", "imlunestrant", "giredestrant"),
    "CDK4/6 inhibitor": ("palbociclib", "ribociclib", "abemaciclib"),
    "PI3Kα inhibitor": ("alpelisib", "inavolisib", "taselisib"),
    "PARP inhibitor": ("olaparib", "talazoparib", "niraparib", "rucaparib", "veliparib"),
    "platinum": ("carboplatin", "cisplatin", "oxaliplatin"),
    "EGFR tyrosine kinase inhibitor": ("erlotinib", "gefitinib", "afatinib", "dacomitinib",
                                       "osimertinib", "lazertinib"),
    "EGFR antibody": ("cetuximab", "panitumumab", "amivantamab"),
    "ALK inhibitor": ("crizotinib", "ceritinib", "alectinib", "brigatinib", "lorlatinib"),
    "TRK inhibitor": ("larotrectinib", "entrectinib", "repotrectinib"),
    "RET inhibitor": ("selpercatinib", "pralsetinib"),
    "MET inhibitor": ("capmatinib", "tepotinib"),
    "KRAS G12C inhibitor": ("sotorasib", "adagrasib"),
    "BRAF inhibitor": ("vemurafenib", "dabrafenib", "encorafenib"),
    "MEK inhibitor": ("trametinib", "cobimetinib", "binimetinib", "selumetinib"),
    "FGFR inhibitor": ("erdafitinib", "pemigatinib", "futibatinib"),
    "IDH inhibitor": ("ivosidenib", "enasidenib", "vorasidenib"),
    "FLT3 inhibitor": ("midostaurin", "gilteritinib", "quizartinib"),
    "BCR-ABL inhibitor": ("imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib",
                          "asciminib"),
    "KIT/PDGFRA inhibitor": ("imatinib", "sunitinib", "regorafenib", "avapritinib", "ripretinib"),
    "BTK inhibitor": ("ibrutinib", "acalabrutinib", "zanubrutinib", "pirtobrutinib"),
    "BCL-2 inhibitor": ("venetoclax",),
    "VEGFR tyrosine kinase inhibitor": ("sorafenib", "sunitinib", "pazopanib", "axitinib",
                                        "cabozantinib", "lenvatinib", "regorafenib",
                                        "vandetanib", "tivozanib", "fruquintinib"),
    "VEGF pathway antibody or trap": ("bevacizumab", "ramucirumab", "aflibercept"),
    "proteasome inhibitor": ("bortezomib", "carfilzomib", "ixazomib"),
    "immunomodulatory drug": ("thalidomide", "lenalidomide", "pomalidomide"),
    "CD20 antibody": ("rituximab", "obinutuzumab", "ofatumumab"),
    "CD38 antibody": ("daratumumab", "isatuximab"),
    "CTLA-4 inhibitor": ("ipilimumab", "tremelimumab"),
    "LAG-3 inhibitor": ("relatlimab",),
    "T-cell engager": ("blinatumomab", "teclistamab", "elranatamab", "talquetamab", "tarlatamab",
                       "glofitamab", "epcoritamab", "mosunetuzumab", "tebentafusp"),
    "CAR T-cell therapy": ("tisagenlecleucel", "axicabtagene ciloleucel",
                           "lisocabtagene maraleucel", "brexucabtagene autoleucel",
                           "idecabtagene vicleucel", "ciltacabtagene autoleucel",
                           "obecabtagene autoleucel"),
    "radiopharmaceutical": ("lutetium lu 177 dotatate", "lutetium lu 177 vipivotide tetraxetan",
                            "radium ra 223 dichloride"),
    "androgen receptor inhibitor": ("bicalutamide", "enzalutamide", "apalutamide",
                                    "darolutamide"),
    "CYP17 inhibitor": ("abiraterone",),
    "GnRH antagonist": ("degarelix", "relugolix"),
    "somatostatin analogue": ("octreotide", "lanreotide"),
    "hypomethylating agent": ("azacitidine", "decitabine"),
    "hedgehog inhibitor": ("vismodegib", "sonidegib"),
    "topoisomerase I inhibitor": ("irinotecan", "topotecan", "liposomal irinotecan"),
    "reduced folate": ("leucovorin", "levoleucovorin"),
    "corticosteroid": ("prednisone", "prednisolone", "dexamethasone", "methylprednisolone",
                       "hydrocortisone"),
    "bone-modifying agent": ("denosumab", "zoledronic acid", "pamidronate", "ibandronate",
                             "clodronate", "alendronate"),
}
# classes held back: each has a member the list held before v0.2, whose classes() result the
# evolution workbench relies on staying as it was (doxorubicin, paclitaxel and pembrolizumab
# had no class). The lead moves a row into CLASSES once that is agreed; nothing reads HELD.
HELD = {
    "anthracycline": ("doxorubicin", "epirubicin", "daunorubicin", "idarubicin",
                      "pegylated liposomal doxorubicin"),
    "taxane": ("paclitaxel", "nab-paclitaxel", "docetaxel", "cabazitaxel"),
    "vinca alkaloid": ("vincristine", "vinblastine", "vinorelbine"),
    "alkylating agent": ("cyclophosphamide", "ifosfamide", "bendamustine", "chlorambucil",
                         "melphalan", "busulfan", "carmustine", "lomustine", "temozolomide",
                         "dacarbazine", "procarbazine", "thiotepa", "streptozocin"),
    "antimetabolite": ("fluorouracil", "capecitabine", "gemcitabine", "methotrexate",
                       "pemetrexed", "pralatrexate", "cytarabine", "fludarabine", "cladribine",
                       "clofarabine", "nelarabine", "mercaptopurine", "thioguanine",
                       "trifluridine"),
    "HER2 antibody": ("trastuzumab", "pertuzumab", "margetuximab", "zanidatamab"),
    "HER2 tyrosine kinase inhibitor": ("lapatinib", "neratinib", "tucatinib"),
    "PD-1 inhibitor": ("pembrolizumab", "nivolumab", "cemiplimab", "dostarlimab",
                       "retifanlimab", "toripalimab", "tislelizumab"),
    "PD-L1 inhibitor": ("atezolizumab", "durvalumab", "avelumab"),
    "antibody-drug conjugate": _CONJUGATE,
    "GnRH agonist": ("goserelin", "leuprolide", "triptorelin"),
    "mTOR inhibitor": ("everolimus", "temsirolimus"),
    "AKT inhibitor": ("capivasertib",),
}

# words a course name holds that are not drug names, each with its reason. Taken from
# tumorkit/workbench/treatment.py (NOT_DRUG_WORDS, three review rounds) and extended with the
# routes, schedule, joining, diluent, salt and setting words a reviewer found missing.
_SCHEDULE = "a schedule or cycle word, not a drug"
_COURSE = "a word for a kind of course that names no drug"
_UNIT = "a unit"
_ROUTE = "a route of administration"
_JOIN = "a joining word"
_SALT = "a salt written after a drug's base name"
_SETTING = "a word for the setting or line of a course"
_TRIAL = "a trial label (control arm, arm A)"
_DOSE = "a dose word"
_CHEMO = "a word for chemotherapy or a regimen"
SCHEDULE, CHEMO = _SCHEDULE, _CHEMO  # read by drugs.py
# the reasons that let a word stand beside a short regimen acronym ("AC x4", "Adjuvant AC",
# "Control arm AC q3w", "AC chemotherapy"); a number, a unit, a dose, a route, a dosing
# frequency or another course word beside one does not ("MAP 65", "500 mg PO AC", "VAC therapy")
BESIDE_A_REGIMEN = (_SCHEDULE, _SETTING, _CHEMO, _TRIAL)
NOT_DRUG_WORDS = {
    **dict.fromkeys(("weekly", "every", "biweekly", "monthly", "cycle", "cycles", "day",
                     "days", "week", "weeks", "maintenance", "induction", "consolidation",
                     "dose-dense", "dd", "wk", "wks"), _SCHEDULE),
    # a dosing frequency, kept apart from cycle words: beside one, AC is a prescription's timing
    # ("Capecitabine BID AC"), never the regimen
    **dict.fromkeys(("daily", "twice", "once", "bid", "tid", "qid", "bd", "tds", "od"),
                    "a dosing frequency"),
    **dict.fromkeys(("dose", "doses", "high-dose", "low-dose"), _DOSE),
    # only these course words may stand beside a short acronym ("AC chemotherapy"); "BEAM
    # radiation" and "VAC therapy" mean something else
    **dict.fromkeys(("chemotherapy", "chemo", "regimen"), _CHEMO),
    **dict.fromkeys(("radiotherapy", "radiation", "surgery", "immunotherapy", "therapy",
                     "treatment"), _COURSE),
    **dict.fromkeys(("mg", "g", "mcg", "ug", "kg", "m2", "ml", "iu", "unit", "units", "auc"),
                    _UNIT),
    **dict.fromkeys(("h", "hr", "hrs", "hour", "hours", "min", "minutes"), "a unit of time"),
    **dict.fromkeys(("iv", "po", "sc", "sq", "subq", "im", "oral", "subcutaneous", "intravenous",
                     "intramuscular", "infusion", "injection", "ivpb"), _ROUTE),
    **dict.fromkeys(("tablet", "tablets", "capsule", "capsules"), "a dosage form"),
    **dict.fromkeys(("premedication", "premed", "rescue"), "a word for a supportive use"),
    **dict.fromkeys(("arm", "control", "experimental"), _TRIAL),
    **dict.fromkeys(("and", "plus", "with", "then", "followed", "by", "on", "in", "of", "for",
                     "at"), _JOIN),
    **dict.fromkeys(("saline", "dextrose"), "a diluent"),
    **dict.fromkeys(("hydrochloride", "acetate", "mesylate", "disodium", "sodium", "calcium",
                     "citrate", "tosylate", "ditosylate", "malate", "maleate", "dimaleate",
                     "tartrate", "besylate", "sulfate", "sulphate", "phosphate"), _SALT),
    **dict.fromkeys(("adjuvant", "neoadjuvant", "perioperative", "palliative", "salvage", "line",
                     "first-line", "second-line", "third-line"), _SETTING),
    "hyaluronidase": "an enzyme co-formulated for subcutaneous delivery "
                     "(trastuzumab/hyaluronidase), not an anticancer drug",
}
# shapes of words that are not drug names (matched whole, lower case), each with its reason;
# from treatment.py's NOT_DRUG_SHAPES and _DOSE, with AUC5, C1-6, q3wk, q8h and an enzyme's suffix
NOT_DRUG_SHAPES = (
    (r"q[0-9]{1,2}(?:[wdh]|wks?)?|q[wdh]", _SCHEDULE + " (q3w, q3, q3wk, qw, q2d, q8h)"),
    (r"x[0-9]{1,3}", _SCHEDULE + " (x6: six cycles)"),
    (r"c[0-9]{1,3}(?:-[0-9]{1,3})?(?:d[0-9]{1,3})?", _SCHEDULE + " (C3, C1-6, C3D1)"),
    (r"d[0-9]{1,3}(?:-[0-9]{1,3})?", _SCHEDULE + " (D1, D1-14)"),
    (r"auc[0-9]+(?:\.[0-9]+)?", "a dose (AUC5)"),
    (r"hyaluronidase-[a-z]{4}", "an enzyme co-formulated for subcutaneous delivery, with its "
                                "four-letter suffix"),
    (r"[0-9].*", "a dose or schedule fragment: a word that starts with a digit and is not a drug "
                 "code (3-weekly, 175mg)"),
)
# a word that is not a drug name only with the word after it (both lower case): a single c, d, q
# or x followed by a number is a schedule written with a space (x 6, q 3 weeks, D 1, C 3); "arm"
# followed by one letter, or a number with an optional letter, is a trial arm's label (Arm A,
# Arm 2b); "arm" before two letters (arm AC) labels nothing
BEFORE_A_NUMBER = ("c", "d", "q", "x")
ARM_LABEL = r"[a-z]|[0-9]{1,2}[a-z]?"
# two words that together are not a drug name, with the reason
NOT_DRUG_PAIRS = {
    ("hyaluronidase", "human"): "the enzyme's full name (rituximab and hyaluronidase human)",
    ("dose", "dense"): _SCHEDULE + " (dose dense)",
}
# a prescription's timing: before meals, after meals, at bedtime, as needed. AC is read as the
# regimen first, where it stands alone or carries its doses (AC 60/600); a word of these that
# is not read as timing stays in rest, never dropped ("She received AC", "500 mg PO AC").
TIMING = ("ac", "pc", "hs", "prn")
# AC and PC have other meanings (the regimen AC, a pneumococcal vaccine's PC...): they are timing
# only in a prescription's stretch, one that names a drug and holds a dosing frequency, a route
# or a dose in mg that is not per square metre ("Ondansetron 8 mg PO AC", "Omeprazole 20 mg PO
# PC"); elsewhere they stay in rest ("Pembrolizumab PC x4", "Dexamethasone AC"). PRN and HS are
# timing wherever their stretch names a drug.
TIMING_IN_A_PRESCRIPTION = ("ac", "pc")
PRESCRIPTION_REASONS = ("a dosing frequency", "a route of administration")
# the units a short acronym's doses may carry ("AC 60/600 mg/m2", "Carboplatin AUC 5"); any
# other unit beside one refuses it ("MAP 120/80 mmHg")
DOSE_UNITS = ("mg", "m2", "kg", "auc")
# a word after a partnered alias's ":", "=" or "(" that makes it a score, not a drug
# ("Nivolumab, IPI: 3", "IPI (high-intermediate)")
SCORE_WORDS = ("low", "intermediate", "high", "low-intermediate", "high-intermediate", "score",
               "risk")
# an alias read only where it is joined to its partner drug, by + / , a hyphen or "and" and
# nothing else (ipi/nivo, 5FU/LV): alias -> (generic name, partner). It is guarded as a short
# acronym is, so a number or a score word beside it stops it. "ipi" alone is the International
# Prognostic Index (IPI score 3, R-IPI); "LV" alone is the left ventricle.
PARTNERED_ALIASES = {"ipi": ("ipilimumab", "nivolumab"), "lv": ("leucovorin", "fluorouracil")}
PARTNER_JOIN = r"\s*(?:[+/,-]|and)\s*"
# a word beside a drug's name that makes it another product: the phrase is never read as the
# plain drug ("Liposomal cytarabine" stays in rest); the liposomal products the list holds are
# names of their own (pegylated liposomal doxorubicin, liposomal irinotecan)
FORMULATIONS = ("liposomal", "liposome", "liposomes", "pegylated", "nanoliposomal")
# a plain drug beside a formulation word (past a bracket or a salt word: "Doxorubicin
# (liposomal)", "Irinotecan hydrochloride liposome") is read as its liposomal generic when the
# list holds one and the word fits it; any other drug keeps the whole phrase in rest. "non" or
# "non-" just before the word or the name keeps the phrase in rest ("Non-liposomal doxorubicin")
FORMULATION_GENERICS = {
    "doxorubicin": ("pegylated liposomal doxorubicin", FORMULATIONS),
    "irinotecan": ("liposomal irinotecan", ("liposomal", "liposome", "liposomes",
                                            "nanoliposomal")),
}
# where an alias written with a space for its hyphen means something else: alias -> (words just
# before it, words just after it) that stop the spaced form ("Week 5 FU visit": follow-up)
SPACED_FORM_STOPS = {"5-fu": (("week", "weeks", "day", "days", "cycle", "cycles", "month",
                               "months", "year", "years", "visit", "visits"),
                              ("visit", "visits"))}
# the full stop after these titles ends no stretch of text ("Dr. Beam" is a name)
TITLES = ("dr", "mr", "mrs", "ms", "prof")
# shapes that start with a digit but are kept unread, never dropped as a dose, with the reason
KEPT_SHAPES = (
    (r"[0-9]{1,2}-[a-z]{1,3}", "a drug code (9-ab), unless its letters are a unit (10-mg)"),
    (r"[0-9]{1,2}\+[0-9]{1,2}", "a regimen written in numbers (7+3), which the list does not "
                                "read: its drugs vary"),
)
