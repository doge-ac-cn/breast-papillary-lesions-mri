# The reported hot-spot ADC value as a stand-alone diagnostic test — threshold analysis

**Question.** How much discriminative power does a single ADC value (the hot-spot value measured by
the radiologist in the report) have for benign versus malignant breast intraductal papillary
lesions, and can a usable threshold be given, together with its sensitivity and specificity on the
held-out test set?

## Design (fixed before the test set was touched; see the header of `adc_threshold.py`)

- **Analysis set**: all 341 lesions in the merged clinical–radiomics table (all have report ADC
  values; this is the ADC variable used by the radiologist assessment model of the manuscript). The
  train/test split follows the patient-level split of the main study (training 271 lesions / 216
  patients; test 70 lesions / 55 patients).
- **Decision rule**: ADC ≤ threshold → malignant.
- **Thresholds are defined on the training set only**, and each threshold uses the test set only
  once:
  - `youden`: the Youden index J = sensitivity + specificity − 1 is maximized (ties broken by higher
    accuracy, then by the lower threshold) — **primary analysis**;
  - `high_sens`: the smallest threshold whose training-set sensitivity is ≥ 0.95 (fewest missed
    cancers);
  - `high_spec`: the largest threshold whose training-set specificity is ≥ 0.90 (fewest benign
    biopsies);
  - `youden_r05` / `youden_r10`: the Youden threshold rounded to 0.05 / 0.10.
  - An "apparent" Youden threshold over the full cohort of 341 lesions is also computed, for
    description only (it uses the test set and is not treated as a result).
- **Uncertainty**: the AUC uses a DeLong 95% CI; sensitivity, specificity, accuracy, PPV, and NPV on
  the test set use patient-clustered bootstrap percentile 95% CIs (2,000 resamples, seed 2024), with
  Wilson intervals also given; the stability of the training-set Youden threshold is assessed with a
  patient-clustered bootstrap (2,000 resamples).
- Also reported: the performance of each threshold on the 0.80–1.60 grid (step 0.05) in the training
  and test sets; the BI-RADS 4A subgroup at each threshold (exploratory); the AUC of the BI-RADS
  category alone; the patient-level AUC; and a sensitivity analysis of the parsing method.

## Inputs (read-only)

| File | Rows | SHA-256 |
|---|---|---|
| De-identified merged clinical–radiomics table (not deposited; available from the corresponding author) | 341 | `ae8676eb46216f4322f96572a422f197aa9643646bb6942cef6288e9999c46b0` |
| De-identified final cohort list (not deposited; available from the corresponding author) | 341 | `cc8d94bfdf0f3830b3733fafeb95a9bdd4fb317596223607449ac67b3f920fa5` |

Only these four fields are read: `case_key` (used only for the split and the patient-clustered
resampling; never output), `label`, and the ADC-value and BI-RADS-category columns of the shared
table.

**Parsing of the ADC strings**: all 341 entries are "one lesion, one value". The unit part
(`×10-3mm2/s` and its variants, including line breaks, spaces, `X`/`x`, and forms missing the `×`)
is removed first, and the remaining number is taken. One entry is written as "ADC值0.9210-3mm2/s"
(missing the `×`); this analysis reads it as 0.92, whereas the parsing used for Table 1 of the
manuscript (taking the first number in the string) reads it as 0.9210. The two readings differ by
this one lesion and by 0.001; the script asserts that, under both readings, the mean ± SD of Table 1
is identical to two decimal places, and that the Youden threshold and the test-set results are
unaffected (Section 6 of `SUMMARY.md`).

## Outputs

- `results/adc_threshold_results.json`: all results (full precision)
- `results/threshold_grid.csv`: each threshold on the grid × training/test sets
- `results/operating_points.csv`: training-set and test-set performance of each threshold, with
  bootstrap intervals
- `SUMMARY.md`: generated from the JSON by `make_summary.py`
- `run.log`: log of the deposited run

No per-lesion files are written.

## Reproducing

```
cd adc_threshold
python adc_threshold.py
python make_summary.py
```

Expected inputs: the two tables in `../data_deidentified/` under the names used in the script
(`merged_clinical_radiomics_deid.csv`, `cohort_list_deid.csv`). Environment: Python 3.12.7,
numpy 2.5.2, pandas 2.3.3, scipy 1.18.1, scikit-learn 1.9.1.

## Results (see `SUMMARY.md` for details)

- AUC of the ADC value alone: 0.835 for the full cohort and 0.836 for the held-out test set (DeLong
  95% CI 0.733–0.938); BI-RADS category alone 0.789 / 0.822.
- Training-set Youden threshold 1.20 ×10⁻³ mm²/s: test-set sensitivity 92% (22/24), specificity 63%
  (29/46), NPV 94%, PPV 56%.
- High-sensitivity threshold 1.30: test-set sensitivity 96%, specificity 46%, NPV 95%.
  High-specificity threshold 0.92: specificity 89%, sensitivity 50%, PPV 71%.
- The threshold is unstable: the 95% range of the training-set bootstrap is 1.00–1.20 (between 1.00
  and 1.20 the Youden index differs by less than 0.07); the test set has only 24 malignant lesions,
  so the intervals for both sensitivity and specificity are wide.

## Interpretation limits

- The threshold comes from hot-spot measurements in routine reports — single center, single scanner,
  single protocol, with ROI size and location not recorded; it does not apply to whole-tumor ADC
  statistics (the manuscript shows that the two differ considerably in discriminative power), and it
  cannot be transferred directly to other measurement protocols.
- Low ADC is also common in benign papillomas, hence the low specificity: the value is suited to
  "ruling out" (malignancy is unlikely when the ADC is above the threshold) rather than to
  "confirming" a diagnosis on its own.
- When comparing the threshold with the literature, note the differences in measurement methodology.
