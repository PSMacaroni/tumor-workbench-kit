# Published scales as functions

`tumorkit/scales.py` holds published scores and indices as small pure functions. Each takes its
inputs as arguments (never a patient file) and returns:

| Key | What it holds |
|---|---|
| `score` | the number or category, or None when an input is missing or refused |
| `group` | the group the published scheme puts it in, or None |
| `missing`, `reasons` | the inputs not given or refused, and why |
| `inputs` | the inputs as given, text cut to 40 characters |
| `source` | a `model.Source` naming the paper or guideline, what was read and when |
| `about` | what the group means, as the source's finding in its own cohort |
| `evidence` | observed for a definition (a grade, a class, a stage); model inference for an estimate |
| `derived_in` | the disease the scale was derived and validated in |

Nothing is guessed: a missing input gives a None score. Nothing raises on bad input (NaN, inf,
text such as "6,500", a bool where a number goes, a word such as "yes" where true or false goes).
No function computes a dose.

| Function | Rule | Source, and what was read |
|---|---|---|
| `albi(bilirubin_umol_l, albumin_g_l)` | 0.66 x log10 bilirubin - 0.085 x albumin; grade 1 at most -2.60, grade 2 to -1.39, grade 3 above | Johnson 2015, J Clin Oncol, full text (PMC4322258) |
| `cockcroft_gault(age, weight_kg, creatinine_mg_dl, sex)` | (140 - age) x weight / (72 x creatinine), x 0.85 female; mL/min; model inference | Cockcroft and Gault 1976, Nephron; the publisher's abstract states the formula |
| `ckd_stage(egfr)` | KDIGO GFR categories G1 to G5 (90, 60, 45, 30, 15) | KDIGO 2024 CKD guideline, Table 2, page S137, read in the PDF |
| `hys_law(alt_xuln, ast_xuln, bilirubin_xuln, alp_xuln)` | aminotransferase above 3, bilirubin at least 2, ALP below 2 (x ULN); no other explanation always "not assessed" | FDA DILI guidance 2009, section IV.D.4 (page 16) and page 5, read in the PDF |
| `iss(beta2_microglobulin_mg_l, albumin_g_dl)` | I: b2M below 3.5 and albumin at least 3.5; III: b2M at least 5.5; II otherwise | Greipp 2005, J Clin Oncol, abstract |
| `r_iss(iss_stage, high_risk_fish, ldh_above_uln)` | I: ISS I, no high-risk FISH, normal LDH; III: ISS III and either; II otherwise | Palumbo 2015, J Clin Oncol, abstract |
| `imdc(karnofsky, months, haemoglobin_below_lln, calcium_above_uln, neutrophils_above_uln, platelets_above_uln)` | one point each; favourable 0, intermediate 1-2, poor 3-6 | Heng 2009, J Clin Oncol, abstract |
| `igcccg(histology, primary_site, nonpulmonary_visceral_metastases, afp_ng_ml, hcg_iu_l, ldh_xuln, afp_normal=None)` | good / intermediate / poor by site, metastases and markers; seminoma by metastases, needs a normal AFP | IGCCCG 1997 abstract; the cut points read in the EAU testicular cancer guideline (secondary) |
| `gleason_grade_group(primary, secondary)` | 3+3 is 1, 3+4 is 2, 4+3 is 3, 8 is 4, 9-10 is 5 | Epstein 2016 (ISUP 2014 consensus) and Epstein 2016 (Eur Urol), abstracts |

Notes from the reading:
- The Palumbo 2015 abstract writes ISS III as beta2-microglobulin above 5.5 mg/L; Greipp 2005,
  the ISS's own source, writes at least 5.5. `iss` follows Greipp.
- The FDA guidance gives two wordings: the definition (page 5) says 3-fold or greater
  aminotransferase and bilirubin above 2 x ULN; the listing of possible cases (page 16) says
  above 3, at least 2, and ALP below 2. `hys_law` uses the listing, the one with an ALP number.
- Cockcroft-Gault was fitted before creatinine assays were standardised, and its female factor
  was estimated (NKF's page says so); it is an estimate, never a basis for a dose here.
- A KDIGO category of one eGFR is not a CKD diagnosis: CKD needs the criteria for at least 3
  months (Table 1), and G1 or G2 without kidney damage is not CKD.

## Left out, and why

| Scale | Why |
|---|---|
| Child-Pugh | Pugh 1973 graded prothrombin time; the INR cut points used now (1.7, 2.3) vary between secondary sources (some use 2.2), and no primary source with INR was read |
| Nottingham Prognostic Index | Galea 1992's abstract gives the three groups' survival but not the formula or the cut points; not verified |
| IPI, FLIPI, modified Glasgow, Royal Marsden, LIPI | marked unverified in the research note; not read |
| Residual Cancer Burden | the formula is under a patent claim |
| ECOG from Karnofsky | not wanted: no conversion is shipped |
