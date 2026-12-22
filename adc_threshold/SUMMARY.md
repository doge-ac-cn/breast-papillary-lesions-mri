# Reported hot-spot ADC as a stand-alone test - results summary

Run: 2026-12-22 16:23. Units: ADC in ×10⁻³ mm²/s. Rule: ADC ≤ threshold → malignant; thresholds derived in the training set only.

Analysis set: 341 lesions (114 malignant, 227 benign) in 271 patients; training set 271 lesions (90 malignant, 216 patients); test set 70 lesions (24 malignant, 55 patients).

## 1. AUC of single variables (lower ADC / higher BI-RADS category = malignant)

| Variable | All lesions | Training set | Test set |
|---|---|---|---|
| Reported hot-spot ADC (lesion level) | 0.835 (0.792-0.879); cluster bootstrap 0.787-0.878 | 0.835 (0.786-0.883); cluster bootstrap 0.781-0.889 | 0.836 (0.733-0.938); cluster bootstrap 0.719-0.927 |
| BI-RADS category | 0.789 (0.737-0.841) | 0.781 (0.721-0.841) | 0.822 (0.718-0.926) |
| Reported hot-spot ADC (patient level) | 0.851 (0.805-0.897) | 0.849 (0.797-0.901) | 0.847 (0.742-0.952) |

AUC with DeLong 95% CI; for the lesion-level ADC also the patient-cluster bootstrap 95% CI (1,000 resamples).

## 2. Operating points (thresholds from the training set)

| Point | Threshold | Training: sens / spec | Test: sens (95% CI) | Test: spec (95% CI) | Accuracy | PPV | NPV | Test TP / FN / TN / FP |
|---|---|---|---|---|---|---|---|---|
| youden | 1.20 | 91% / 62% | 92% (79-100%) | 63% (47-78%) | 73% | 56% | 94% | 22 / 2 / 29 / 17 |
| high_sens | 1.30 | 96% / 45% | 96% (88-100%) | 46% (30-60%) | 63% | 48% | 95% | 23 / 1 / 21 / 25 |
| high_spec | 0.92 | 51% / 90% | 50% (33-65%) | 89% (80-97%) | 76% | 71% | 77% | 12 / 12 / 41 / 5 |
| youden_r05 | 1.20 | 91% / 62% | 92% (79-100%) | 63% (47-78%) | 73% | 56% | 94% | 22 / 2 / 29 / 17 |
| youden_r10 | 1.20 | 91% / 62% | 92% (79-100%) | 63% (47-78%) | 73% | 56% | 94% | 22 / 2 / 29 / 17 |

95% CIs by patient-cluster bootstrap of the test set (2,000 resamples). `high_sens`: smallest training threshold with sensitivity ≥ 0.95; `high_spec`: largest training threshold with specificity ≥ 0.9; `youden_r05` / `youden_r10`: Youden threshold rounded to 0.05 / 0.10 (identical here because the Youden threshold is already a multiple of 0.10).

Apparent Youden threshold in all 341 lesions (uses the test set; descriptive only): 1.20, sensitivity 91.2%, specificity 62.6%.

## 3. Stability of the training-set Youden threshold (patient-cluster bootstrap of the training set)

2000 resamples: median 1.11, interquartile range 1.01-1.20, 2.5th-97.5th percentiles 1.00-1.20. Share of resamples within 0.05 of the point estimate: 39%; within 0.10: 58%. Most frequent resampled thresholds: 1.20 (27%), 1.01 (22%), 1.07 (9%), 1.12 (7%), 1.19 (7%), 1.09 (6%), 1.10 (6%), 1.11 (5%).

Largest Youden index in the training set: 1.20 (J = 0.535). At every grid point between 1.00 and 1.20 the index is within 0.06 of this maximum, so the optimum moves within this range between resamples.

## 4. Round thresholds (training and test set)

| Threshold | Training: sens / spec | Training: PPV / NPV | Test: sens / spec | Test: PPV / NPV | Test TP / FN / TN / FP |
|---|---|---|---|---|---|
| 0.80 | 24% / 97% | 79% / 72% | 25% / 96% | 75% / 71% | 6 / 18 / 44 / 2 |
| 0.85 | 36% / 93% | 73% / 74% | 33% / 96% | 80% / 73% | 8 / 16 / 44 / 2 |
| 0.90 | 42% / 91% | 69% / 76% | 46% / 93% | 79% / 77% | 11 / 13 / 43 / 3 |
| 0.95 | 54% / 88% | 70% / 80% | 63% / 87% | 71% / 82% | 15 / 9 / 40 / 6 |
| 1.00 | 67% / 82% | 65% / 83% | 63% / 87% | 71% / 82% | 15 / 9 / 40 / 6 |
| 1.05 | 71% / 76% | 60% / 84% | 67% / 78% | 62% / 82% | 16 / 8 / 36 / 10 |
| 1.10 | 81% / 71% | 58% / 88% | 79% / 72% | 59% / 87% | 19 / 5 / 33 / 13 |
| 1.15 | 84% / 64% | 54% / 89% | 88% / 67% | 58% / 91% | 21 / 3 / 31 / 15 |
| 1.20 | 91% / 62% | 55% / 93% | 92% / 63% | 56% / 94% | 22 / 2 / 29 / 17 |
| 1.25 | 92% / 55% | 51% / 93% | 96% / 59% | 55% / 96% | 23 / 1 / 27 / 19 |
| 1.30 | 96% / 45% | 46% / 95% | 96% / 46% | 48% / 95% | 23 / 1 / 21 / 25 |
| 1.35 | 97% / 38% | 44% / 96% | 96% / 39% | 45% / 95% | 23 / 1 / 18 / 28 |
| 1.40 | 98% / 33% | 42% / 97% | 96% / 30% | 42% / 93% | 23 / 1 / 14 / 32 |
| 1.45 | 98% / 27% | 40% / 96% | 96% / 28% | 41% / 93% | 23 / 1 / 13 / 33 |
| 1.50 | 99% / 24% | 39% / 98% | 96% / 26% | 40% / 92% | 23 / 1 / 12 / 34 |
| 1.55 | 100% / 19% | 38% / 100% | 96% / 22% | 39% / 91% | 23 / 1 / 10 / 36 |
| 1.60 | 100% / 17% | 38% / 100% | 96% / 20% | 38% / 90% | 23 / 1 / 9 / 37 |

## 5. BI-RADS 4A lesions at each threshold (exploratory)

Benign 4A lesions above the threshold (ADC higher than the threshold) and malignant 4A lesions above it (missed by the rule).

| Point | Threshold | All 4A: benign above / malignant above (of benign / malignant) | Training 4A | Test 4A | Test 4A: sensitivity / specificity |
|---|---|---|---|---|---|
| youden | 1.20 | 60 / 3 (of 98 / 26) | 51 / 3 (of 79 / 20) | 9 / 0 (of 19 / 6) | 100% / 47% |
| high_sens | 1.30 | 43 / 1 (of 98 / 26) | 36 / 1 (of 79 / 20) | 7 / 0 (of 19 / 6) | 100% / 37% |
| high_spec | 0.92 | 88 / 14 (of 98 / 26) | 70 / 10 (of 79 / 20) | 18 / 4 (of 19 / 6) | 33% / 95% |
| youden_r05 | 1.20 | 60 / 3 (of 98 / 26) | 51 / 3 (of 79 / 20) | 9 / 0 (of 19 / 6) | 100% / 47% |
| youden_r10 | 1.20 | 60 / 3 (of 98 / 26) | 51 / 3 (of 79 / 20) | 9 / 0 (of 19 / 6) | 100% / 47% |

## 6. Sensitivity analysis

Leading-number parse (the convention of Table 1 of the manuscript; differs in 1 lesion, 0.9210 instead of 0.92): Youden threshold 1.20; test sensitivity 91.7%, specificity 63.0%; test AUC 0.836.

## 7. Reading

- The reported hot-spot ADC alone discriminated benign from malignant lesions with an AUC of 0.835 in all lesions and 0.836 in the held-out test set.
- A threshold of 1.20 ×10⁻³ mm²/s (Youden index, training set) gave a test sensitivity of 92% and a specificity of 63%: an ADC above this value makes malignancy unlikely (NPV 94%), whereas a low value is common in benign papillomas.
- The threshold is imprecise: its bootstrap 95% range is 1.00-1.20, and the test-set CIs of sensitivity and specificity are wide (24 malignant and 46 benign test lesions).
- The values are hot-spot measurements taken from routine reports on one scanner and protocol; they do not apply to whole-lesion ADC statistics or to other measurement protocols without validation.
