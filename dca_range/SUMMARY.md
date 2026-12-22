# Threshold range of the BI-RADS 4A decision curve (Fig. 7B)

Run: 2026-12-23. Design: read-only analysis of the three aggregate arrays behind Fig. 7B
(`thresholds`, `net_benefit_model`, `net_benefit_all` of `inputs/stratification_4a_reference.json`,
key `birads4a.dca`); grid 0.01–0.99 in steps of 0.01 (99 points); no model refitted, no lesion-level
data read.

## Result

- Net benefit of the combined radiologist assessment + radiomics model above **both** the biopsy-all
  strategy and the biopsy-none strategy at every grid threshold from **0.01 to 0.68** (68 contiguous
  points); first threshold without benefit 0.69.
- Above the biopsy-all strategy across the whole grid (0.01–0.99); no ties with biopsy-all.

| Threshold | Net benefit, model | Net benefit, biopsy-all |
|---|---|---|
| 0.20 | 0.120 | 0.050 |
| 0.24 | 0.124 | 0.000 |
| 0.30 | 0.149 | −0.086 |
| 0.40 | 0.067 | −0.267 |

Largest net benefit of the model on the grid: 0.233 at threshold 0.01.

## Reading

The manuscript quotes the range "at all thresholds from 0.01 to 0.68". With 6 malignant lesions in
the 4A test subset the curve is imprecise; the analysis is reported as exploratory.

Environment: Python 3.12.7, numpy 2.5.2.
