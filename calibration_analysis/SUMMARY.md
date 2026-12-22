# Supplementary analyses: Table 1 variables, 4A interval estimates, calibration of the locked models, external calibration

Run: 2026-12-22 18:39. Design: seed 2024; patient-cluster bootstrap 2000 resamples; Wilson CIs for proportions; DeLong CI for AUC; calibration slope and intercept from logistic regression of the outcome on logit(predicted probability); Brier score; 10-bin ECE (the same formulas as in the primary analysis).

## 1. Additional Table 1 variables (341 lesions)

| Variable | Benign (n = 227), mean ± SD | Malignant (n = 114), mean ± SD | P (Mann–Whitney U) |
|---|---|---|---|
| Shortest diameter (mm) | 8.0 ± 5.0 | 13.4 ± 10.1 | 1.94e-07 |
| Volume (mm³) | 901.8 ± 2819.7 | 4181.1 ± 8704.4 | 6.68e-08 |
| ROI density | 1759.8 ± 570.3 | 1686.9 ± 487.0 | 0.11 |

SD is the population SD (ddof = 0), the convention of Table 1. ROI density is the density of the lesion region of interest on the peak-enhancement phase; it has no unit in the study record.

## 2. BI-RADS 4A test subset (n = 25; 6 malignant): CIs

- AUC: 0.851 (DeLong 95% CI 0.669–1.000).
- Below the full-test-set threshold 0.300: 17/25 = 68.0% (Wilson 95% CI 48.4–82.8%).
- Malignant lesions missed at 0.300: 1/6 = 16.7% (Wilson 95% CI 3.0–56.4%).
- Malignancy rate: 6/25 = 24.0% (Wilson 95% CI 11.5–43.4%).
- below_0_2: 12/25 = 48.0% (Wilson 95% CI 30.0–66.5%).
- missed_0_2: 1/6 = 16.7% (Wilson 95% CI 3.0–56.4%).
- below_0_4: 20/25 = 80.0% (Wilson 95% CI 60.9–91.1%).
- missed_0_4: 3/6 = 50.0% (Wilson 95% CI 18.8–81.2%).

## 3. Calibration: five locked models and the two combined models in the 4A subset

| Analysis | n (malignant) | Slope (bootstrap 95% CI) | Intercept | Brier | ECE | Valid resamples |
|---|---|---|---|---|---|---|
| clin | 70 (24) | 3.50 (2.45–7.63) | -0.11 | 0.141 | 0.190 | 2000 |
| rad | 70 (24) | 1.72 (0.78–3.36) | 0.58 | 0.184 | 0.111 | 2000 |
| dl | 70 (24) | 3.08 (1.32–5.45) | 0.19 | 0.205 | 0.117 | 2000 |
| cr | 70 (24) | 1.20 (0.83–2.25) | 0.35 | 0.121 | 0.158 | 2000 |
| crdl | 70 (24) | 1.17 (0.81–2.13) | 0.36 | 0.121 | 0.171 | 2000 |
| cr_4a | 25 (6) | 1.44 (0.52–171.10) | 0.25 | 0.126 | 0.165 | 1997 |
| crdl_4a | 25 (6) | 1.43 (0.57–12.20) | 0.29 | 0.127 | 0.175 | 1997 |

The point estimates reproduce the primary calibration results exactly. The 4A-subset CIs are wide (upper limit of the slope CI for the combined radiologist assessment + radiomics model: 171.1); they are not reported in the supplement.

## 4. External calibration: 2.5D model on BreastDCEDL_AMBL, no adaptation (75 lesions, 52 patients)

| DICOM time point | n (malignant) | AUC | Slope (bootstrap 95% CI) | Intercept | Brier | ECE |
|---|---|---|---|---|---|---|
| Pre-contrast | 75 (43) | 0.747 | 0.46 (0.25–0.81) | 0.65 | 0.232 | 0.199 |
| Early post-contrast | 75 (43) | 0.729 | 0.31 (0.12–0.60) | 0.43 | 0.242 | 0.212 |
| Late post-contrast | 75 (43) | 0.754 | 0.39 (0.12–0.82) | 0.46 | 0.231 | 0.203 |

## 5. Reading

- Shortest diameter and volume were larger in malignant lesions (P < .001); ROI density did not differ (P = .110), so the three additional Table 1 rows show that the previously unreported model variables behave as expected.
- The 4A point estimates have wide Wilson intervals with 6 malignant lesions; this is stated in the manuscript text.
- The five locked models had internal slopes above 1 (section 3); on the external dataset the 2.5D model had slopes well below 1 at all three time points, i.e. overconfident predictions under domain shift, and Brier scores above the internal values.
