"""The data the evolution workbench reads: a cited table of resistance routes keyed by the cancer's
name in lower case (breast only, from MuFFLe++ ``evolution.TABLE``, MIT), the papers behind it,
the receptor groups a row's subtype is read with, and the general constraints the view applies.

Every row names the context that raises it (a recorded drug class, the receptor status, an
observed change), the event, what each source's abstract reports (cohort and frequency, nothing
beyond it), what in a record would count as seeing the event (``seen_as``), how the sources found
it (``found_by``) and the setting they studied. Every PMID and DOI was checked against PubMed on
``VERIFIED`` (MuFFLe++); a row whose source could not be verified was not kept. A frequency is a
cohort's figure, never this patient's probability. A row says what a source observed, in whom,
for clinician review: never a drug to give, and never a test to order.

Drug classes are ``tumorkit.drugs`` class names; this module holds no drug list of its own.
"""

from __future__ import annotations

from tumorkit.drugs import ENDOCRINE

VERIFIED = "2026-10-20"  # every PMID and DOI in SOURCES checked against PubMed that day (MuFFLe++)

SOURCES = {  # key -> (short cite, journal, PMID, DOI, title as PubMed lists it)
    "angus2019": ("Angus et al. 2019", "Nat Genet", "31570896", "10.1038/s41588-019-0507-7",
                  "The genomic landscape of metastatic breast cancer highlights changes in "
                  "mutation and signature frequencies"),
    "aurilio2014": ("Aurilio et al. 2014", "Eur J Cancer", "24269135",
                    "10.1016/j.ejca.2013.10.004",
                    "A meta-analysis of oestrogen receptor, progesterone receptor and human "
                    "epidermal growth factor receptor 2 discordance between primary breast cancer "
                    "and metastases"),
    "bertheau2013": ("Bertheau et al. 2013", "Breast", "24074787", "10.1016/j.breast.2013.07.005",
                     "p53 in breast cancer subtypes and new insights into response to "
                     "chemotherapy"),
    "bertucci2019": ("Bertucci et al. 2019", "Nature", "31118521", "10.1038/s41586-019-1056-z",
                     "Genomic characterization of metastatic breast cancers"),
    "bidard2022": ("Bidard et al. 2022 (PADA-1)", "Lancet Oncol", "36183733",
                   "10.1016/S1470-2045(22)00555-1",
                   "Switch to fulvestrant and palbociclib versus no switch in advanced breast "
                   "cancer with rising ESR1 mutation during aromatase inhibitor and palbociclib "
                   "therapy (PADA-1)"),
    "bidard2025": ("Bidard et al. 2025 (SERENA-6)", "N Engl J Med", "40454637",
                   "10.1056/NEJMoa2502929",
                   "First-Line Camizestrant for Emerging ESR1-Mutated Advanced Breast Cancer"),
    "condorelli2018": ("Condorelli et al. 2018", "Ann Oncol", "29236940",
                       "10.1093/annonc/mdx784",
                       "Polyclonal RB1 mutations and acquired resistance to CDK 4/6 inhibitors "
                       "in patients with metastatic breast cancer"),
    "costa2020": ("Costa et al. 2020", "Cancer Discov", "31594766",
                  "10.1158/2159-8290.CD-18-0830",
                  "PTEN Loss Mediates Clinical Cross-Resistance to CDK4/6 and PI3Kα "
                  "Inhibitors in Breast Cancer"),
    "dumay2013": ("Dumay et al. 2013", "Int J Cancer", "22886769", "10.1002/ijc.27767",
                  "Distinct tumor protein p53 mutants in breast cancer subgroups"),
    "fribbens2016": ("Fribbens et al. 2016", "J Clin Oncol", "27269946",
                     "10.1200/JCO.2016.67.3061",
                     "Plasma ESR1 Mutations and the Treatment of Estrogen Receptor-Positive "
                     "Advanced Breast Cancer"),
    "gerstung2020": ("Gerstung et al. 2020", "Nature", "32025013", "10.1038/s41586-019-1907-7",
                     "The evolutionary history of 2,658 cancers"),
    "harveyjones2024": ("Harvey-Jones et al. 2024", "Ann Oncol", "38244928",
                        "10.1016/j.annonc.2024.01.003",
                        "Longitudinal profiling identifies co-occurring BRCA1/2 reversions, "
                        "TP53BP1, RIF1 and PAXIP1 mutations in PARP inhibitor-resistant "
                        "advanced breast cancer"),
    "hartmaier2018": ("Hartmaier et al. 2018", "Ann Oncol", "29360925", "10.1093/annonc/mdy025",
                      "Recurrent hyperactive ESR1 fusion proteins in endocrine therapy-resistant "
                      "breast cancer"),
    "juric2015": ("Juric et al. 2015", "Nature", "25409150", "10.1038/nature13948",
                  "Convergent loss of PTEN leads to clinical resistance to a PI(3)Kα "
                  "inhibitor"),
    "kingston2024": ("Kingston et al. 2024", "Cancer Discov", "37982575",
                     "10.1158/2159-8290.CD-22-1387",
                     "ESR1 F404 Mutations and Acquired Resistance to Fulvestrant in ESR1-Mutant "
                     "Breast Cancer"),
    "lefebvre2016": ("Lefebvre et al. 2016", "PLoS Med", "28027327",
                     "10.1371/journal.pmed.1002201",
                     "Mutational Profile of Metastatic Breast Cancers: A Retrospective Analysis"),
    "li2018": ("Li et al. 2018", "Cancer Cell", "30537512", "10.1016/j.ccell.2018.11.006",
               "Loss of the FAT1 Tumor Suppressor Promotes Resistance to CDK4/6 Inhibitors via "
               "the Hippo Pathway"),
    "loibl2014": ("Loibl et al. 2014", "J Clin Oncol", "25199759", "10.1200/JCO.2014.55.7876",
                  "PIK3CA mutations are associated with lower rates of pathologic complete "
                  "response to anti-human epidermal growth factor receptor 2 (her2) therapy in "
                  "primary HER2-overexpressing breast cancer"),
    "majewski2015": ("Majewski et al. 2015", "J Clin Oncol", "25559818",
                     "10.1200/JCO.2014.55.2158",
                     "PIK3CA mutations are associated with decreased benefit to neoadjuvant "
                     "human epidermal growth factor receptor 2-targeted therapies in breast "
                     "cancer"),
    "mao2020": ("Mao et al. 2020", "Clin Cancer Res", "32723837",
                "10.1158/1078-0432.CCR-19-3958",
                "Acquired FGFR and FGF Alterations Confer Resistance to Estrogen Receptor (ER) "
                "Targeted Therapy in ER(+) Metastatic Breast Cancer"),
    "nayar2019": ("Nayar et al. 2019", "Nat Genet", "30531871", "10.1038/s41588-018-0287-5",
                  "Acquired HER2 mutations in ER(+) metastatic breast cancer confer resistance "
                  "to estrogen receptor-directed therapies"),
    "oleary2018": ("O'Leary et al. 2018 (PALOMA-3)", "Cancer Discov", "30206110",
                   "10.1158/2159-8290.CD-18-0264",
                   "The Genetic Landscape and Clonal Evolution of Breast Cancer Resistance to "
                   "Palbociclib plus Fulvestrant in the PALOMA-3 Trial"),
    "pearson2020": ("Pearson et al. 2020", "Clin Cancer Res", "31591187",
                    "10.1158/1078-0432.CCR-18-4044",
                    "Inactivating NF1 Mutations Are Enriched in Advanced Breast Cancer and "
                    "Contribute to Endocrine Therapy Resistance"),
    "razavi2018": ("Razavi et al. 2018", "Cancer Cell", "30205045",
                   "10.1016/j.ccell.2018.08.008",
                   "The Genomic Landscape of Endocrine-Resistant Advanced Breast Cancers"),
    "razavi2019": ("Razavi et al. 2019", "Nat Med", "31768066", "10.1038/s41591-019-0652-7",
                   "High-intensity sequencing reveals the sources of plasma circulating "
                   "cell-free DNA variants"),
    "razavi2020": ("Razavi et al. 2020", "Nat Cancer", "32864625", "10.1038/s43018-020-0047-1",
                   "Alterations in PTEN and ESR1 promote clinical resistance to alpelisib plus "
                   "aromatase inhibitors"),
    "robinson2013": ("Robinson et al. 2013", "Nat Genet", "24185510", "10.1038/ng.2823",
                     "Activating ESR1 mutations in hormone-resistant metastatic breast cancer"),
    "schiavon2015": ("Schiavon et al. 2015", "Sci Transl Med", "26560360",
                     "10.1126/scitranslmed.aac7551",
                     "Analysis of ESR1 mutation in circulating tumor DNA demonstrates evolution "
                     "during therapy for metastatic breast cancer"),
    "schrijver2018": ("Schrijver et al. 2018", "J Natl Cancer Inst", "29315431",
                      "10.1093/jnci/djx273",
                      "Receptor Conversion in Distant Breast Cancer Metastases: A Systematic "
                      "Review and Meta-analysis"),
    "shah2012": ("Shah et al. 2012", "Nature", "22495314", "10.1038/nature10933",
                 "The clonal and mutational evolution spectrum of primary triple-negative breast "
                 "cancers"),
    "silwalpandit2014": ("Silwal-Pandit et al. 2014", "Clin Cancer Res", "24803582",
                         "10.1158/1078-0432.CCR-13-2943",
                         "TP53 mutation spectrum in breast cancer is subtype specific and has "
                         "distinct prognostic relevance"),
    "toy2013": ("Toy et al. 2013", "Nat Genet", "24185512", "10.1038/ng.2822",
                "ESR1 ligand-binding domain mutations in hormone-resistant breast cancer"),
    "waks2020": ("Waks et al. 2020", "Ann Oncol", "32245699", "10.1016/j.annonc.2020.02.008",
                 "Reversion and non-reversion mechanisms of resistance to PARP inhibitor or "
                 "platinum chemotherapy in BRCA1/2-mutant metastatic breast cancer"),
    "wander2020": ("Wander et al. 2020", "Cancer Discov", "32404308",
                   "10.1158/2159-8290.CD-19-1390",
                   "The Genomic Landscape of Intrinsic and Acquired Resistance to "
                   "Cyclin-Dependent Kinase 4/6 Inhibitors in Patients with Hormone "
                   "Receptor-Positive Metastatic Breast Cancer"),
    "xu2020": ("Xu et al. 2020", "Nat Genet", "31932695", "10.1038/s41588-019-0554-0",
               "ARID1A determines luminal identity and therapeutic response in "
               "estrogen-receptor-positive breast cancer"),
    "yates2015": ("Yates et al. 2015", "Nat Med", "26099045", "10.1038/nm.3886",
                  "Subclonal diversification of primary breast cancer revealed by multiregion "
                  "sequencing"),
    "yates2017": ("Yates et al. 2017", "Cancer Cell", "28810143", "10.1016/j.ccell.2017.07.005",
                  "Genomic Evolution of Breast Cancer Metastasis and Relapse"),
}

STRENGTH = {1: "randomized trials", 2: "trial cohorts or meta-analyses",
            3: "clinical cohorts", 4: "case series or laboratory models"}
NOT_STATED = "not stated in the abstract"
# a row's subtype is read with these groups: a group is positive when any member is stated
# positive, negative when every member is stated negative (MuFFLe++ evolution._documented); a
# statement of the group itself ("hormone receptor positive") counts too
RECEPTOR_GROUPS = {"breast": {"HR": ("ER", "PR"), "HER2": ("HER2",)}}
GROUP_NAMES = {"HR": "hormone receptor", "HER2": "HER2"}
# the names a profile or a report gives a marker, lower case, a trailing " status" dropped
MARKER_NAMES = {"breast": {
    "er": "ER", "estrogen receptor": "ER", "oestrogen receptor": "ER", "esr1 protein": "ER",
    "pr": "PR", "pgr": "PR", "progesterone receptor": "PR",
    "her2": "HER2", "her2/neu": "HER2", "her-2": "HER2", "her2 neu": "HER2", "erbb2": "HER2",
    "hr": "HR", "hormone receptor": "HR", "hormone receptors": "HR"}}
HR_POS, HR_POS_HER2_NEG, HER2_POS = {"HR": True}, {"HR": True, "HER2": False}, {"HER2": True}
CTDNA = "ctDNA with matched white-cell sequencing"
# the ligand-binding-domain changes the cited abstracts name, in the kit's short protein form:
# Toy et al. 2013 Y537S, Y537N, D538G; Robinson et al. 2013 L536Q, Y537S, Y537C, D538G. Another
# ESR1 change is a change in the gene, for review, not the event
ESR1_LBD = ("p.L536Q", "p.Y537S", "p.Y537N", "p.Y537C", "p.D538G")
ESR1_F404 = ("p.F404L", "p.F404I", "p.F404V")  # Kingston et al. 2024
_ENDOCRINE = list(ENDOCRINE["breast"])


def _e(source: str, says: str, cohort: str = "", frequency: str = "") -> dict:
    """One piece of evidence: the paper and what its abstract reports, nothing more."""
    return {"source": source, "says": says, "cohort": cohort,
            "frequency": frequency or NOT_STATED}


# Each row: id, event, genes, under (drug classes: a row with any is raised only when a course of
# one is recorded), needs (genes that must hold an observed change), subtype, strength, fits
# (which observed change is the event: "loss" a nonsense, frameshift or splice-site change; a
# tuple of the changes the sources name; "any" any change that alters the protein; "review" none
# is the event, a change in the gene is a line for review; None nothing in the record is read as
# it), with (another change of the row's genes the event needs beside it), cn (gene -> the stated
# copy-number calls that are the event), cn_review (calls that are only a line for review),
# not_read (why a fits-None row is not read), civic (a regex on a saved CIViC item's profile),
# seen_as, found_by, setting, support (sources about the row's class or setting), context
# (related sources about another class or setting: shown, never cited by an alert), against.
_BREAST: list[dict] = [
    {"id": "esr1-ai", "event": "ESR1 ligand-binding-domain mutation", "genes": ["ESR1"],
     "under": ["aromatase inhibitor"], "needs": [], "subtype": HR_POS, "strength": 1,
     "fits": ESR1_LBD,
     "seen_as": "an ESR1 change the cited abstracts name (L536Q, Y537S, Y537N, Y537C, D538G) "
                "first reported by a sample taken after a recorded aromatase inhibitor began",
     "found_by": CTDNA + " (every 2 to 3 months in SERENA-6), or sequencing of a progressing "
                 "lesion",
     "setting": "aromatase-inhibitor therapy for metastatic disease, before progression: the "
                "setting PADA-1 and SERENA-6 studied",
     "civic": r"\bESR1 (?:[A-Z]\d+[A-Z]|Mutation)\b",
     "support": [
         _e("schiavon2015", "ESR1 mutations were found only in ER-positive patients previously "
            "exposed to an aromatase inhibitor, and were commonly selected by therapy for "
            "metastatic disease", "171 women with advanced breast cancer; ctDNA by digital PCR",
            "36.4% (16 of 44) when the aromatase inhibitor was first given for metastatic "
            "disease"),
         _e("fribbens2016", "Plasma ESR1 mutations were associated with acquired resistance to a "
            "prior aromatase inhibitor", "baseline plasma of two phase 3 trials (SoFEA, "
            "PALOMA-3)", "39.1% (63 of 161) in SoFEA; 25.3% (91 of 360) in PALOMA-3"),
         _e("toy2013", "Ligand-binding-domain mutations (Y537S, Y537N, D538G) drove ER-dependent "
            "transcription without hormone and reduced the efficacy of ER antagonists",
            "two cohorts of metastatic ER-positive tumors", "14 of 80"),
         _e("robinson2013", "Activating ligand-binding-domain mutations, all in patients treated "
            "with anti-estrogens and estrogen deprivation", "11 patients with ER-positive "
            "metastatic breast cancer (exome and transcriptome)", "6 of 11"),
         _e("bidard2022", "A rising ESR1 mutation was found in blood during first-line aromatase "
            "inhibitor plus palbociclib; the 172 randomized patients had it before progression "
            "on imaging", "randomized phase 3: "
            "1,017 monitored, 172 randomized", "279 of 1,017 (27%) developed a rising ESR1 "
            "mutation"),
         _e("bidard2025", "ESR1 mutations were described as the most common mechanism of "
            "acquired resistance to an aromatase inhibitor plus a CDK4/6 inhibitor; ctDNA was "
            "tested every 2 to 3 months", "randomized phase 3: 3,256 tested",
            "315 of 3,256 tested were randomized (not a mutation rate)"),
         _e("razavi2020", "ESR1 activating mutations expanded in number and allele fraction "
            "during alpelisib plus an aromatase inhibitor and were associated with resistance",
            "phase I/II trial, 44 evaluable patients, tumor and plasma"),
     ],
     "against": [
         _e("schiavon2015", "Rarely acquired during adjuvant aromatase-inhibitor therapy: 5.8% "
            "(3 of 52) when the first exposure was adjuvant, and 0 of 32 biopsies after "
            "progression on an adjuvant aromatase inhibitor (an independent cohort)") | {
             "applies": "adjuvant"},
         _e("bidard2022", "The trial studied first-line aromatase inhibitor plus palbociclib for "
            "ER-positive, HER2-negative advanced disease; other settings are outside it"),
     ]},
    {"id": "esr1-serd", "event": "New ESR1 mutation (notably Y537S) under fulvestrant",
     "genes": ["ESR1"], "under": ["SERD"], "needs": [], "subtype": HR_POS, "strength": 2,
     "fits": ESR1_LBD,
     "seen_as": "an ESR1 change the cited abstracts name (L536Q, Y537S, Y537N, Y537C, D538G) "
                "first reported by a sample taken after a recorded SERD began",
     "found_by": "paired ctDNA at baseline and at the end of treatment (PALOMA-3)",
     "setting": "progression on fulvestrant, with or without a CDK4/6 inhibitor; in PALOMA-3 it "
                "was common in patients progressing later and uncommon in those progressing "
                "early",
     "civic": r"\bESR1 (?:[A-Z]\d+[A-Z]|Mutation)\b",
     "support": [
         _e("oleary2018", "Paired baseline and end-of-treatment ctDNA: new driver mutations "
            "emerged in PIK3CA and ESR1 after fulvestrant with or without palbociclib, in "
            "particular ESR1 Y537S; acquired mutations from fulvestrant are a major driver of "
            "resistance to the combination", "195 patients with paired ctDNA"),
     ],
     "against": [
         _e("oleary2018", "Evolution of driver mutations was uncommon in patients progressing "
            "early on palbociclib plus fulvestrant"),
     ]},
    {"id": "esr1-f404", "event": "ESR1 F404 mutation in cis with an activating ESR1 mutation",
     "genes": ["ESR1"], "under": ["SERD"], "needs": ["ESR1"], "subtype": HR_POS, "strength": 2,
     "fits": ESR1_F404, "with": ESR1_LBD + ("p.E380Q",),
     "seen_as": "an ESR1 F404 change (F404L, F404I, F404V) first reported by a sample taken "
                "after a recorded SERD began, in a file that also holds an activating ESR1 "
                "change (L536Q, Y537S, Y537N, Y537C, D538G or E380Q); whether the two are in cis "
                "is not read from the record",
     "found_by": "ctDNA covering ESR1 codon 404, with matched white-cell sequencing "
                 "(PlasmaMATCH)",
     "setting": "fulvestrant once an activating ESR1 mutation is present",
     "civic": r"\bESR1 F404",
     "support": [
         _e("kingston2024", "Novel ESR1 F404 mutations (F404L, F404I, F404V) were acquired in "
            "cis with activating ESR1 mutations; compound mutants were resistant to fulvestrant "
            "in cell models", "PlasmaMATCH cohort A: fulvestrant for activating ESR1 mutations "
            "in ctDNA; 69 patients with baseline and end-of-treatment ctDNA", "3 of 69 (4%)"),
     ],
     "against": []},
    {"id": "rb1-cdk46", "event": "RB1 loss-of-function mutation", "genes": ["RB1"],
     "under": ["CDK4/6 inhibitor"], "needs": [], "subtype": HR_POS, "strength": 2,
     "fits": "loss", "cn": {"RB1": (-2,)},
     "seen_as": "a nonsense, frameshift or splice-site RB1 change, or an RB1 deep deletion as "
                "the file calls it, first reported by a sample taken after a recorded CDK4/6 "
                "inhibitor began; another RB1 change is a line for review",
     "found_by": CTDNA + ", or sequencing of a progressing lesion",
     "setting": "progression on a CDK4/6 inhibitor (after 5, 8 and 13 months in Condorelli et "
                "al.'s three patients)",
     "civic": r"\bRB1 (?!PHOSPHORYLATION)",
     "support": [
         _e("oleary2018", "RB1 mutations emerged only in the palbociclib plus fulvestrant arm, "
            "in a minority of patients", "195 patients with paired ctDNA",
            "6 of 127 (4.7%)"),
         _e("condorelli2018", "Acquired RB1 mutations in ctDNA after a CDK4/6 inhibitor, absent "
            "from the specimens taken before it", "3 patients with metastatic breast cancer",
            "3 patients (a case series)"),
         _e("li2018", "Loss-of-function mutations in FAT1 and RB1 were linked to CDK4/6-inhibitor "
            "resistance", "348 ER-positive breast cancers treated with CDK4/6 inhibitors"),
         _e("wander2020", "RB1 loss was one of eight resistance mechanisms",
            "exome sequencing of 59 tumors exposed to CDK4/6 inhibitors",
            "the eight mechanisms together in 66% of resistant tumors"),
         _e("costa2020", "Some tumors acquired RB loss at progression",
            "serial biopsies and rapid autopsies, ribociclib plus letrozole"),
     ],
     "against": [
         _e("oleary2018", "A minority event: 4.7% of patients on palbociclib plus fulvestrant"),
     ]},
    {"id": "fat1-cdk46", "event": "FAT1 loss-of-function mutation", "genes": ["FAT1"],
     "under": ["CDK4/6 inhibitor"], "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "loss", "cn": {"FAT1": (-2,)},
     "seen_as": "a nonsense, frameshift or splice-site FAT1 change, or a FAT1 deep deletion as "
                "the file calls it, first reported by a sample taken after a recorded CDK4/6 "
                "inhibitor began; a panel that does not list FAT1 cannot show it",
     "found_by": "sequencing of tumors treated with CDK4/6 inhibitors",
     "setting": "progression on a CDK4/6 inhibitor",
     "civic": r"\bFAT1\b",
     "support": [
         _e("li2018", "FAT1 loss raised CDK6 through the Hippo pathway (YAP and TAZ), and "
            "loss-of-function FAT1 mutations were linked to CDK4/6-inhibitor resistance",
            "348 ER-positive breast cancers treated with CDK4/6 inhibitors"),
     ],
     "against": []},
    {"id": "akt1-cdk46", "event": "Activating AKT1 alteration", "genes": ["AKT1"],
     "under": ["CDK4/6 inhibitor"], "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "review",
     "seen_as": "an activating AKT1 change first reported by a sample taken after a recorded "
                "CDK4/6 inhibitor began; the abstracts name no change, so an AKT1 change is a "
                "line for review and never read as the event",
     "found_by": "exome sequencing of tumors exposed to CDK4/6 inhibitors",
     "setting": "progression on a CDK4/6 inhibitor",
     "civic": r"\bAKT1\b",
     "support": [
         _e("wander2020", "Activating AKT1 alterations were among eight resistance mechanisms "
            "(with RB1 loss, activating RAS, AURKA, CCNE2, ERBB2 and FGFR2 alterations, and loss "
            "of ER expression)", "exome sequencing of 59 tumors exposed to CDK4/6 inhibitors",
            "the eight mechanisms together in 66% of resistant tumors"),
     ],
     "context": [
         _e("pearson2020", "AKT1 mutations were enriched in advanced compared with primary "
            "breast cancer", "ABC-Bio: 210 advanced breast cancer samples, 41-gene panel",
            "7.14% of samples"),
         _e("bertucci2019", "AKT1 was mutated more often in HR-positive, HER2-negative "
            "metastatic cancers than in early cancers (TCGA)", "617 metastatic breast cancers, "
            "381 HR-positive and HER2-negative"),
     ],
     "against": [
         _e("wander2020", "AKT1, RAS and AURKA were, to the authors' knowledge, not shown before "
            "as CDK4/6-inhibitor resistance mechanisms: one study so far"),
     ]},
    {"id": "pten-loss", "event": "PTEN loss", "genes": ["PTEN"],
     "under": ["CDK4/6 inhibitor", "PI3Kα inhibitor"], "needs": [], "subtype": HR_POS,
     "strength": 2, "fits": "loss", "cn": {"PTEN": (-2,)}, "cn_review": {"PTEN": (-1,)},
     "seen_as": "a nonsense, frameshift or splice-site PTEN change, or a PTEN deep deletion as "
                "the file calls it, first reported by a sample taken after a recorded CDK4/6 or "
                "PI3Kα inhibitor began; a loss of one copy is a line for review (the sources "
                "describe copy loss with further alterations or lost expression)",
     "found_by": "tumor and plasma sequencing; serial biopsies and rapid autopsies, with copy "
                 "loss and lost expression read on biopsies",
     "setting": "progression on a CDK4/6 inhibitor or a PI3Kα inhibitor; Costa et al. describe "
                "one event that may limit both",
     "civic": r"\bPTEN (?!Expression)",
     "support": [
         _e("razavi2020", "Loss-of-function PTEN mutations in patients with resistance to "
            "alpelisib plus an aromatase inhibitor", "phase I/II trial, 44 evaluable patients, "
            "tumor and plasma", "25% of patients with resistance"),
         _e("costa2020", "Some tumors lost PTEN expression at progression; PTEN loss promoted "
            "CDK4/6-inhibitor resistance in models, and the authors note it also causes "
            "resistance to PI3Kα inhibitors (cross-resistance)",
            "serial biopsies and rapid autopsies, ribociclib plus letrozole"),
         _e("juric2015", "Under the PI3Kα inhibitor alpelisib (BYL719) all 14 metastatic "
            "sites of the index patient had PTEN copy loss, and refractory lesions had further, "
            "different PTEN alterations: convergent loss of PTEN", "an index patient (rapid "
            "autopsy, 14 sites) and 6 other patients on alpelisib",
            "acquired biallelic PTEN loss in 1 of the 6 others"),
     ],
     "against": [
         _e("juric2015", "A small series: seven patients"),
     ]},
    {"id": "brca-reversion", "event": "BRCA1/2 reversion (a secondary mutation restoring the "
     "protein)", "genes": ["BRCA1", "BRCA2"], "under": ["PARP inhibitor", "platinum"],
     "needs": ["BRCA1", "BRCA2"], "subtype": {}, "strength": 3,
     "fits": None,
     "not_read": "a reversion is not told from another BRCA1/2 change by gene and change",
     "seen_as": "a second BRCA1 or BRCA2 change, in a sample after a recorded PARP inhibitor or "
                "platinum, that restores the reading frame",
     "found_by": CTDNA + "; RAD51 foci on biopsies for restored homologous recombination",
     "setting": "PARP-inhibitor or platinum therapy: in 10 of Harvey-Jones et al.'s patients the "
                "reversion was in ctDNA before clinical progression",
     "civic": r"\bBRCA[12]\b",
     "support": [
         _e("harveyjones2024", "Reversions were the most prevalent resistance; reversions seen "
            "before the next treatment were associated with a shorter time to progression",
            "47 patients with BRCA1/2- or PALB2-mutant metastatic breast cancer progressing on "
            "HRD-targeted therapy; serial ctDNA", "60% of patients"),
         _e("waks2020", "After progression on a PARP inhibitor or platinum, half the patients "
            "had acquired at least one somatic reversion likely to restore BRCA1/2 protein, with "
            "RAD51 foci after resistance", "8 patients with BRCA1/2-mutant metastatic breast "
            "cancer, biopsies before and after resistance", "4 of 8 (50%)"),
     ],
     "against": [
         _e("harveyjones2024", "Non-reversion mechanisms (loss of TP53BP1, RIF1 or PAXIP1) "
            "were seen too, sometimes with a reversion"),
     ]},
    {"id": "erbb2-endocrine", "event": "Activating ERBB2 (HER2) mutation", "genes": ["ERBB2"],
     "under": _ENDOCRINE, "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "review",
     "seen_as": "an activating ERBB2 mutation (not an amplification) first reported by a sample "
                "taken after a recorded endocrine therapy began; the abstracts name no change, "
                "so an ERBB2 change is a line for review and never read as the event",
     "found_by": CTDNA + ", or sequencing of a progressing lesion",
     "setting": "after resistance to endocrine therapy; Nayar et al.'s models were also "
                "resistant to palbociclib",
     "civic": r"\bERBB2 (?!Amplification|Overexpression|Expression)[A-Z]",
     "context": [
         _e("pearson2020", "HER2 mutations were enriched in advanced compared with primary "
            "breast cancer", "ABC-Bio: 210 advanced breast cancer samples", "6.19% of samples"),
     ],
     "support": [
         _e("nayar2019", "Activating HER2 mutations in metastatic biopsies after resistance to "
            "aromatase inhibitors, tamoxifen or fulvestrant, absent from the treatment-naive "
            "primary in 4 of 5 and mutually exclusive with ESR1 mutations; resistant to "
            "tamoxifen, fulvestrant and palbociclib in cell models",
            "8 patients with ER-positive metastatic breast cancer", "8 patients (no rate given)"),
         _e("razavi2018", "Activating ERBB2 mutations were more than twice as common in "
            "endocrine-resistant tumors", "1,918 breast cancers, 692 previously exposed to "
            "hormonal therapy", "with the other MAPK and ER-regulator alterations, 22% of tumors"),
     ],
     "against": []},
    {"id": "nf1-endocrine", "event": "NF1 loss-of-function mutation", "genes": ["NF1"],
     "under": _ENDOCRINE, "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "loss", "cn": {"NF1": (-2,)},
     "seen_as": "a nonsense, frameshift or splice-site NF1 change, or an NF1 deep deletion as "
                "the file calls it, first reported by a sample taken after a recorded endocrine "
                "therapy began; another NF1 change is a line for review",
     "found_by": CTDNA + ", or sequencing of a progressing lesion",
     "setting": "after resistance to endocrine therapy",
     "civic": r"\bNF1\b",
     "support": [
         _e("pearson2020", "NF1 mutations were frequently acquired in advanced disease, absent "
            "from the primary; NF1 loss caused endocrine resistance in ER-positive cell lines",
            "ABC-Bio: 210 advanced breast cancer samples, with matched primaries in a subset",
            "8.10% of samples"),
         _e("razavi2018", "NF1 loss-of-function mutations were more than twice as common in "
            "endocrine-resistant tumors and, with the other MAPK alterations, mutually exclusive "
            "with ESR1 mutations", "1,918 breast cancers, 692 previously exposed to hormonal "
            "therapy", "with the other MAPK and ER-regulator alterations, 22% of tumors"),
     ],
     "context": [
         _e("bertucci2019", "NF1 was mutated more often in HR-positive, HER2-negative metastatic "
            "cancers than in early cancers and was associated with poor outcome",
            "617 metastatic breast cancers, 381 HR-positive and HER2-negative"),
     ],
     "against": []},
    {"id": "fgfr-endocrine", "event": "FGFR pathway alteration (FGFR1, FGFR2 or FGF3 "
     "amplification; FGFR2 mutation)", "genes": ["FGFR1", "FGFR2", "FGF3"],
     "under": _ENDOCRINE, "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "review", "cn": {"FGFR1": (2,), "FGFR2": (2,), "FGF3": (2,)},
     "seen_as": "an FGFR1, FGFR2 or FGF3 amplification as the file calls it, first reported by a "
                "sample taken after a recorded endocrine therapy began; an FGFR2 mutation is a "
                "line for review (the abstract names none)",
     "found_by": "exome sequencing of paired biopsies before and after resistance",
     "setting": "after resistance to ER-directed therapy; Mao et al. saw cross-resistance to "
                "palbociclib in cell models",
     "civic": r"\bFGFR[12]\b|\bFGF3\b",
     "support": [
         _e("mao2020", "FGFR pathway alterations in post-resistance biopsies, half of them "
            "acquired or enriched under ER-directed therapy", "paired pre- and post-resistance "
            "biopsies from 60 patients (exome)", "24 of 60 (40%) after resistance; 12 of the 24 "
            "acquired or enriched"),
     ],
     "context": [
         _e("wander2020", "Activating FGFR2 alterations were among eight CDK4/6-inhibitor "
            "resistance mechanisms", "exome sequencing of 59 tumors exposed to CDK4/6 "
            "inhibitors"),
     ],
     "against": []},
    {"id": "esr1-fusion", "event": "ESR1 fusion (a rearrangement that loses the ligand-binding "
     "domain)", "genes": ["ESR1"], "under": _ENDOCRINE, "needs": [], "subtype": HR_POS,
     "strength": 3, "fits": None,
     "not_read": "the kit's sequencing entries hold point changes and copy number, not "
                 "rearrangements",
     "seen_as": "an ESR1 rearrangement reported by an assay that calls rearrangements",
     "found_by": "mate-pair, RNA and targeted DNA sequencing able to call rearrangements; a "
                 "test for ESR1 point mutations alone does not report them",
     "setting": "endocrine therapy for metastatic disease; the authors suggest the enrichment "
                "may follow more aggressive endocrine therapy after ESR1 point mutations",
     "civic": r"\bESR1\b.*(?:Fusion|::)",
     "support": [
         _e("hartmaier2018", "ESR1 rearrangements were enriched in ER-positive metastatic "
            "disease and co-occurred with ESR1 missense mutations; the fusions lack the "
            "ligand-binding domain and were ligand-independent and hyperactive in vitro",
            "three cohorts, including 9,542 profiled solid tumors and 254 ctDNA samples",
            "at least 1% of metastatic breast cancers (a lower bound), at least 10 times "
            "enriched in ctDNA"),
     ],
     "against": []},
    {"id": "arid1a-endocrine", "event": "ARID1A inactivating mutation", "genes": ["ARID1A"],
     "under": _ENDOCRINE, "needs": [], "subtype": HR_POS, "strength": 3,
     "fits": "loss", "cn": {"ARID1A": (-2,)},
     "seen_as": "a nonsense, frameshift or splice-site ARID1A change, or an ARID1A deep deletion "
                "as the file calls it, first reported by a sample taken after a recorded "
                "endocrine therapy began; another ARID1A change is a line for review",
     "found_by": "sequencing of advanced endocrine-resistant tumors; a CRISPR screen",
     "setting": "after resistance to endocrine therapy; the mechanism was shown for ER "
                "degraders such as fulvestrant",
     "civic": r"\bARID1A\b",
     "support": [
         _e("xu2020", "ARID1A inactivating mutations were frequent in advanced "
            "endocrine-resistant ER-positive breast cancer; ARID1A loss caused resistance to ER "
            "degraders by a change from ER-dependent luminal to ER-independent basal-like "
            "cells", "advanced endocrine-resistant ER-positive breast cancers and a CRISPR "
            "screen", "'high frequency' (no rate in the abstract)"),
     ],
     "context": [
         _e("yates2017", "Most distant metastases had acquired driver mutations not seen in "
            "the primary, including mutations inactivating SWI-SNF", "299 samples from 170 "
            "patients with relapsed or metastatic breast cancer"),
     ],
     "against": []},
    {"id": "er-loss", "event": "Loss of ER positivity in a metastasis (receptor conversion)",
     # any subtype: after a conversion the latest statement is negative, so HR_POS would hide it
     "genes": [], "under": [], "needs": [], "subtype": {}, "strength": 2,
     "fits": None, "receptor": "ER",
     "not_read": "a receptor change is the Documents page's to show, and it lists no ER change",
     "seen_as": "a report on a new or progressing lesion stating ER negative after an earlier "
                "report stating ER positive (the Documents page lists each report's statement)",
     "found_by": "IHC for ER on paired primary tumors and metastases",
     "setting": "relapse, or a new lesion",
     "civic": None,
     "support": [
         _e("schrijver2018", "ER positive-to-negative conversion between primary tumors and "
            "paired distant metastases", "meta-analysis of 39 studies",
            "22.5% (95% CI 16.4 to 30.0%)"),
         _e("aurilio2014", "Pooled ER shift from positive to negative between primary and "
            "recurrent tumors", "meta-analysis of 48 articles (4,200 tumors for ER)", "24%"),
     ],
     "context": [
         _e("wander2020", "Loss of ER expression was one of eight CDK4/6-inhibitor resistance "
            "mechanisms", "exome sequencing of 59 tumors exposed to CDK4/6 inhibitors"),
     ],
     "against": [
         _e("aurilio2014", "Heterogeneity between the studies was high (I² 91% for ER) and "
            "most were retrospective"),
     ]},
    {"id": "her2-change", "event": "HER2 status change in a metastasis (gain or loss)",
     "genes": [], "under": [], "needs": [], "subtype": {}, "strength": 2,
     "fits": None, "receptor": "HER2",
     "not_read": "a receptor change is the Documents page's to show, and it lists no HER2 "
                 "change",
     "seen_as": "a report on a new lesion stating a HER2 status other than an earlier report's "
                "(the Documents page lists each report's statement)",
     "found_by": "IHC and in situ hybridization for HER2 on paired primary tumors and "
                 "metastases",
     "setting": "relapse, or a new lesion",
     "civic": None,
     "support": [
         _e("schrijver2018", "HER2 conversion between primary tumors and paired distant "
            "metastases", "meta-analysis of 39 studies", "negative to positive 9.5% (95% CI 7.4 "
            "to 12.1%); positive to negative 21.3% (14.3 to 30.5%)"),
         _e("aurilio2014", "Pooled HER2 shifts between primary and recurrent tumors",
            "meta-analysis of 48 articles (2,987 tumors for HER2)",
            "negative to positive 5%; positive to negative 13%"),
     ],
     "against": [
         _e("schrijver2018", "Conversion rates varied widely between studies"),
     ]},
    {"id": "metastatic-drivers", "event": "Drivers mutated more often in metastatic than in "
     "early HR-positive, HER2-negative disease", "genes": ["TP53", "ESR1", "GATA3", "KMT2C",
                                                         "NCOR1", "AKT1", "NF1", "RIC8A", "RB1"],
     "under": [], "needs": [], "subtype": HR_POS_HER2_NEG, "strength": 3,
     "fits": None,
     "not_read": "the kit's sequencing entries do not say whether a sample is of a metastasis",
     "seen_as": "a change in one of these genes in a sample of a metastasis, not reported by an "
                "earlier sample",
     "found_by": "sequencing of metastatic biopsies against other patients' early cancers",
     "setting": "any later sample: what it may show that the first did not",
     "civic": None,
     "support": [
         _e("bertucci2019", "Nine drivers (TP53, ESR1, GATA3, KMT2C, NCOR1, AKT1, NF1, RIC8A, "
            "RB1) were mutated more often in HR-positive, HER2-negative metastatic cancers than "
            "in early cancers (TCGA); TP53, RB1 and NF1 mutations were associated with poor "
            "outcome", "617 metastatic breast cancers, 381 HR-positive and HER2-negative"),
         _e("lefebvre2016", "ESR1 was both a driver and a metastatic gene; TSC1 and TSC2 "
            "mutations were more common in HR-positive, HER2-negative metastatic than early "
            "cancers (6% vs 0.7%)", "216 metastatic tumor-blood pairs (exome) against 772 TCGA "
            "primaries", "ESR1 mutated or amplified in 27 HR-positive, HER2-negative metastatic "
            "cancers (19%)"),
         _e("angus2019", "Tumor mutational burden doubled and six known drivers were mutated "
            "more often in metastatic than in primary breast cancer", "whole genomes of "
            "metastatic biopsies from 442 patients"),
         _e("yates2017", "Most distant metastases acquired drivers not seen in the primary, from "
            "a wider repertoire of cancer genes than early drivers", "299 samples from 170 "
            "patients with relapsed or metastatic breast cancer"),
     ],
     "against": [
         _e("bertucci2019", "A comparison with other patients' early cancers (TCGA), not with "
            "the same patients' primaries"),
     ]},
    {"id": "tp53-subtype", "event": "TP53 mutation: frequent in basal-like and HER2-amplified "
     "tumors", "genes": ["TP53"], "under": [], "needs": ["TP53"], "subtype": {}, "strength": 3,
     "fits": "any",
     "seen_as": "a TP53 change that alters the protein, in a sequencing entry (the row is about "
                "the subtypes in which it is frequent)",
     "found_by": "sequencing of primary tumors grouped by subtype",
     "setting": "diagnosis: the subtype decides which rows of this table apply",
     "civic": r"\bTP53\b",
     "support": [
         _e("dumay2013", "TP53 mutation frequency differs widely between subgroups: lowest in "
            "luminal, highest in basal tumors", "572 breast tumors",
            "luminal 26%, basal 88%"),
         _e("bertheau2013", "TP53 mutations by subtype; the first important event in luminal "
            "tumors, after PTEN loss in basal-like tumors", "a review",
            "luminal A 17%, luminal B 41%, HER2-amplified 50%, basal-like 88%"),
         _e("shah2012", "In triple-negative cancers TP53, PIK3CA and PTEN mutations seemed "
            "clonally dominant compared with other genes", "104 triple-negative breast cancers"),
         _e("silwalpandit2014", "TP53 mutations carried worse overall and breast-cancer-specific "
            "survival, independently in ER-positive cases", "1,420 tumors (METABRIC)",
            "28.3% of tumors"),
     ],
     "against": [
         _e("shah2012", "In some tumors the clonal frequencies of TP53, PIK3CA and PTEN "
            "mutations were incompatible with founder status"),
     ]},
]

# rows held back until the drug class they need is live in tumorkit.drugs (now in
# drugs_data.HELD); nothing reads them: a row with no class to raise it would read as "this drug
# may not work for this tumor" for a patient who never had it
HELD_ROWS = {"breast": [
    {"id": "pik3ca-her2", "event": "PIK3CA mutation in HER2-positive disease: fewer complete "
     "responses to HER2-targeted therapy", "genes": ["PIK3CA"], "under": ["HER2 antibody"],
     "needs": ["PIK3CA"], "subtype": HER2_POS, "strength": 2, "fits": "any",
     "seen_as": "a PIK3CA change in a tumor whose HER2 status is positive (the HER2 status "
                "decides whether this row applies)",
     "found_by": "tumor sequencing in neoadjuvant trials of HER2-targeted therapy",
     "setting": "neoadjuvant HER2-targeted therapy, the trials' setting",
     "civic": r"\bPIK3CA\b",
     "support": [
         _e("majewski2015", "Activating PIK3CA mutations predicted fewer pathologic complete "
            "responses with neoadjuvant trastuzumab plus lapatinib (28.6% vs 53.1% in wild "
            "type)", "NeoALTTO, HER2-positive early breast cancer",
            "23% of HER2-positive tumors"),
         _e("loibl2014", "PIK3CA mutations were associated with a lower pathologic complete "
            "response rate (19.4% vs 32.8%; OR 0.49)", "504 HER2-positive tumors from "
            "GeparQuattro, GeparQuinto and GeparSixto", "21.4% of patients"),
     ],
     "against": [
         _e("loibl2014", "Disease-free and overall survival did not differ significantly "
            "between mutant and wild type"),
     ]},
]}

TABLE = {"breast": _BREAST}

# the rules this view applies, each with its source; general, with the cancer each cited number
# was measured in
CONSTRAINTS = [
    {"rule": "Drivers do not revert here",
     "text": "An observed driver stays in the file. A later sample that misses it is read as "
             "another place, too little tumor DNA or another lineage, never as the mutation "
             "going away: in breast cancer, Juric et al. 2015 found primary-tumor PIK3CA "
             "mutations no longer detected at progression in 2 of 7 patients. A BRCA1/2 "
             "reversion is a new secondary mutation, not the loss of the first.",
     "sources": ["juric2015", "waks2020"]},
    {"rule": "Metastases do not regress in the record",
     "text": "A metastatic site, once recorded, stays a site the disease reached, even after it "
             "responds: the set of sites only grows. A rule of this view, not a finding.",
     "sources": []},
    {"rule": "A section or one biopsy is not the tumor",
     "text": "A 2D section, or one biopsy, is one place at one time: multiregion sequencing of "
             "primary breast cancers found subclonal diversification with spatial patterns, and "
             "potentially targetable mutations that were subclonal in 13 of 50; whole genomes "
             "of 2,658 cancers of many types showed clonal and subclonal phases. A single "
             "biopsy is a snapshot.",
     "sources": ["yates2015", "gerstung2020"]},
    {"rule": "Blood is not only tumor",
     "text": "Most cell-free DNA mutations in patients with cancer (53.2%) had features of "
             "clonal hematopoiesis: a ctDNA variant needs matched white-cell sequencing before it "
             "counts as the tumor's.",
     "sources": ["razavi2019"]},
    {"rule": "Order is not fixed",
     "text": "The same drivers (PIK3CA, TP53, PTEN, BRCA2, MYC) arose early in some breast "
             "tumors and late in others; clonal order is read per tumor, as alternatives.",
     "sources": ["yates2015", "shah2012"]},
    {"rule": "A cohort's frequency is not this patient's probability",
     "text": "Every frequency in the table is what a cohort showed, under its own treatments and "
             "tests; none is a forecast for this patient. A rule of this view.",
     "sources": []},
]


def source(key: str) -> dict:
    """A paper of ``SOURCES`` with its PubMed and DOI links."""
    cite, journal, pmid, doi, title = SOURCES[key]
    return {"key": key, "cite": cite, "journal": journal, "pmid": pmid, "doi": doi,
            "title": title, "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "doi_url": f"https://doi.org/{doi}"}
