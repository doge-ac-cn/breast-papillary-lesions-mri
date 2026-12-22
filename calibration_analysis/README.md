# Calibration and supplementary analyses

Three supplementary analyses for the manuscript, computed from the archived locked-model scores and
the de-identified cohort tables. No model was retrained.

## Contents

1. **Distributions of the three model variables in Table 1**: shortest diameter, volume, and ROI
   density (the density of the lesion ROI in the peak-enhancement phase of DCE, unitless). All 341
   lesions have values; mean ± SD (population SD, ddof = 0) and two-sided Mann–Whitney U P values
   are given in the same convention as Table 1.
2. **Interval estimates for the BI-RADS 4A test subgroup**: the DeLong 95% CI for the 4A AUC; Wilson
   95% CIs for the 4A malignancy rate, for the number of lesions below each threshold
   (0.2 / 0.3 / 0.4), and for the number of missed malignancies.
3. **Calibration**:
   - patient-clustered bootstrap 95% CIs for the test-set calibration slopes of the five locked
     models (2,000 resamples, patients sampled with replacement; intercepts, Brier scores, and ECEs
     were recomputed and reconciled item by item against `inputs/calibration_reference.json`);
   - the slopes of the two combined models in the 4A subgroup were likewise recomputed and
     bootstrapped (with only 25 lesions the CIs are very wide; their CIs are not reported in the
     supplementary materials of the manuscript);
   - calibration of the 2.5D model on the external BreastDCEDL_AMBL set (75 lesions, 52 patients)
     across its three DICOM phases: slope (including a patient-clustered bootstrap 95% CI over the
     52 patients), intercept, Brier score, and ECE with 10 equal-width bins. No domain adaptation.

## Inputs (read-only)

- The de-identified cohort tables (not deposited; available from the corresponding author):
  `../data_deidentified/merged_clinical_radiomics_deid.csv` and `cohort_list_deid.csv`.
- The locked models' out-of-fold scores for the 70 test lesions (not deposited):
  `../data_deidentified/oof_scores_test70.npz`; its row order matches the test-set row order of the
  clinical table, asserted element-wise against the labels in the script.
- The aggregate reference JSONs included in `inputs/`: `calibration_reference.json`,
  `stratification_4a_reference.json`, `external_transfer_reference.json` (used for reconciliation).
- The external-set score files (not deposited): y_true, y_proba, and patient identifiers for the 75
  lesions of the external set; placed in this folder's `inputs/` directory as
  `external_scores_acq0/1/4.npz`, provided by the corresponding author on request.
- SHA-256 checksums and software versions: see `results/calibration_analysis_results.json`.

## Method details

- Calibration slope / intercept: `LogisticRegression` with the outcome as the dependent variable and
  logit(predicted probability) as the only covariate (no penalty) — the same recipe as the
  calibration of the primary analysis; ECE uses 10 equal-width bins
  (`np.minimum((p*10).astype(int), 9)`). The script asserts that the five models' slopes,
  intercepts, Brier scores, and ECEs agree with `calibration_reference.json` to within
  5×10⁻⁴ / 5×10⁻⁵.
- Bootstrap: patients are resampled with replacement as whole clusters (not per lesion); a resample
  is fitted only if both classes are present, otherwise it is skipped and the number of valid
  resamples is recorded; the 2.5 / 97.5 percentiles are taken.
- Wilson intervals use the standard formula (z = 1.96); the CI for the 4A AUC uses DeLong's method
  (the Sun & Xu 2014 structural-component approach).
- No per-lesion output files are written.

## Outputs

- `results/calibration_analysis_results.json`: all results (full precision)
- `results/calibration_results.csv`: summary of the calibration results
- `SUMMARY.md`: generated from the JSON by `make_summary.py`
- `run.log`: log of the deposited run

## Reproducing

```
cd calibration_analysis
python calibration_analysis.py
python make_summary.py
```

Environment: see the `environment` entry in `calibration_analysis_results.json`. Runtime
approximately 3–5 minutes (10 bootstrap sets × 2,000 resamples each, dominated by the
logistic-regression fits for the 4A subgroup).

## Limitations

- The 4A subgroup has only 25 lesions, 6 malignancies, and 23 patients, so both the Wilson intervals
  and the bootstrap intervals are wide; the CIs of the two combined models' slopes in 4A are unstable
  (the upper bound reaches 171 for one of them), are not reported in the supplementary materials, and only the point estimates
  are retained.
- External calibration was done only for the 2.5D model (the external dataset has no report
  variables, so the combined models cannot be calibrated); the external set has only 75 lesions, so
  the bootstrap intervals remain fairly wide.
- The volume mean ± SD in Table 1 is strongly influenced by a few large lesions (descriptive).
