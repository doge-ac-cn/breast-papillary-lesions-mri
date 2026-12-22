# breast-papillary-lesions-mri

Analysis code and aggregate results for the auxiliary analyses reported in the manuscript
*"Comparison of Radiologist Assessment, DCE-MRI Radiomics and Deep Learning for Differentiating
Benign from Malignant Intraductal Papillary Lesions of the Breast"*. Each folder is self-contained:

| Folder | Analysis | Feeds into the manuscript |
|---|---|---|
| [`adc_threshold`](adc_threshold/) | The reported hot-spot ADC value as a stand-alone diagnostic test: threshold selection on the training set only (Youden / high-sensitivity / high-specificity rules), patient-level clustered bootstrap CIs, threshold-grid and BI-RADS 4A subgroup tables | ADC-threshold results (main text; Table 4; supplement) |
| [`calibration_analysis`](calibration_analysis/) | Supplementary analyses: distributions of three model variables for Table 1; DeLong/Wilson interval estimates for the BI-RADS 4A test subgroup; calibration (slope, intercept, Brier, ECE) of the five locked models with patient-clustered bootstrap CIs, and calibration of the 2.5D model on the three DICOM phases of the external BreastDCEDL AMBL set | Calibration slopes (Fig. 7A) and the 4A-subgroup calibration rows (supplement); 4A interval estimates; Table 1 rows |
| [`dca_range`](dca_range/) | Decision-curve range: the thresholds at which the combined model's net benefit exceeds both reference strategies, read from the arrays behind the plotted curve | Decision-curve sentence (main text, "0.01 to 0.68") and Fig. 7B |

## What is and is not here

**Included.** Analysis scripts, the aggregate result files they produced (JSON/CSV: counts, AUCs,
calibration statistics, confusion-matrix totals per threshold point — no per-lesion rows), run logs,
and the aggregate reference JSONs under `calibration_analysis/inputs/` and `dca_range/inputs/`.

**Not included.** The de-identified cohort tables (per-lesion imaging features and outcomes) and the
model score files. These cannot be deposited here; they are available from the corresponding author
on reasonable request, subject to approval by the institutional review board (see the Data
availability statement in the manuscript). To run the scripts, place them in a folder named
`data_deidentified` next to the analysis folders, under the file names the scripts expect (see each
script's header): `merged_clinical_radiomics_deid.csv`, `cohort_list_deid.csv` (the two tables) and
`oof_scores_test70.npz` (the locked models' out-of-fold scores for the 70 test lesions); the three
external-set score files go in `calibration_analysis/inputs/` as
`external_scores_acq0/1/4.npz`. `dca_range` runs out of the box because its only input is an
aggregate file included in `inputs/`.

No patient identifiers exist anywhere in this repository.

## Reproducing

Developed on Windows, Python 3.12 (`numpy`, `pandas`, `scipy`, `scikit-learn`; versions recorded in
each result JSON under `environment`). From the repository root:

```bash
cd dca_range && python dca_range.py                    # ~1 s, fully self-contained
cd ../adc_threshold && python adc_threshold.py && python make_summary.py             # needs the tables
cd ../calibration_analysis && python calibration_analysis.py && python make_summary.py  # needs tables + scores
```

Each folder has its own `README.md` (design fixed before looking at the test set, inputs with
SHA-256 checksums, interpretation limits) and a machine-generated `SUMMARY.md`. `calibration_analysis`
asserts its recomputed values against the aggregate reference JSONs included in its `inputs/`, so a
rerun flags any drift; `adc_threshold` asserts its ADC parse against the Table 1 statistics computed
from the tables.

## Provenance

All numbers in these result files were produced by the scripts in this repository from the
de-identified cohort data; the manuscript's figures and tables were generated from these files. No
result value was typed by hand.

## License and citation

Code is released under the MIT License (see [LICENSE](LICENSE)). To cite the study, use the
manuscript once published; see [CITATION.cff](CITATION.cff) for machine-readable metadata.
