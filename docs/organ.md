# Organ function workbench

`tumorkit/workbench/organ.py` (key `organ`, title "Organ function", kinds `("lab",)`, page
`app.views.organ:render`) applies the scales a file can feed from its labs and profile. The
scales themselves are in `tumorkit/scales.py` (docs/scales.md). Nothing here recommends, and no
dose is computed anywhere.

## Kidney: `organ.kidney(file)`
- The latest eGFR from `labs.kidney` (2021 CKD-EPI, model inference, with its stated accuracy)
  and its KDIGO GFR category (`scales.ckd_stage`).
- The trend of the dated creatinine values when there are three or more in one unit: the labs
  workbench's log-linear fit with its 95% interval (model inference; its minimums are
  placeholders and say so).
- A creatinine clearance (Cockcroft-Gault) needs a body weight, which the file does not hold:
  listed as missing.

## Liver: `organ.liver(file)`
- ALBI (`scales.albi`) from the latest bilirubin and albumin taken at most 14 days apart (a
  placeholder window), each converted through `labs_reference` (bilirubin mg/dL x 17.1 to
  umol/L, albumin g/dL x 10 to g/L). The finding is labelled "derived in hepatocellular
  carcinoma", and on a file of another cancer it says the file is outside the derivation. No
  alert comes from ALBI.
- Child-Pugh is not computed (docs/scales.md says why); what a class would need is listed.

## Liver injury: `organ.liver_injury(file)`
- A window opens at each treatment entry's start, drugs given alongside included
  (`labs_kinetics.windows`), because any drug can injure the liver; values after the start up
  to the entry's end count. The lines of therapy are not used here.
- Each value is a multiple of its own upper limit (the lab report's interval, else the reference
  table's). A value with no upper limit above zero is left out and counted.
- Per window: the peak ALT, AST, bilirubin and ALP multiples; `scales.hys_law` on the peaks;
  the eDISH point (peak aminotransferase against peak bilirubin, log axes, lines at 3 and 2).
- Three laboratory conditions met on one date (the guidance's "concurrently"): an alert,
  consequence 3, "asks for review of other causes", never named as drug-induced liver injury.
- Met only with the two values at most 30 days apart (a placeholder pairing; the guidance gives
  no number of days): a line for clinician review at the top of the page (`organ.review`), no
  alert.
- The fourth condition, no other explanation, is always "not assessed".

## Findings and alerts

| Key | Evidence | When |
|---|---|---|
| `organ:kidney:egfr` | model inference | an eGFR exists |
| `organ:kidney:trend` | model inference | 3 or more dated creatinine values, a fit |
| `organ:liver:albi` | observed (a published grade) | a bilirubin and albumin pair |
| `organ:liver:hys:<treatment entry id>` | observed | one per treatment window |
| alert `organ:kidney:egfr:category` | model inference, KDIGO threshold | category G4 or G5, consequence 2 |
| alert `organ:liver:hys:<treatment entry id>` | observed, FDA threshold | all three on one date, consequence 3 |

## What a later contract change should add
Body weight (for a creatinine clearance), performance status (Karnofsky or ECOG, for IMDC),
and clinician-graded ascites and encephalopathy (with INR, for a Child-Pugh class), each as a
dated entry or profile field.
