# Threshold range of the BI-RADS 4A decision curve

The decision curve of the manuscript for the BI-RADS 4A test subgroup (Fig. 7B) is drawn from three
aggregate arrays — `thresholds`, `net_benefit_model`, `net_benefit_all` — stored in
`inputs/stratification_4a_reference.json` (key `birads4a.dca`). This script reads those arrays and
reports the range of thresholds at which the combined model's net benefit exceeds both the biopsy-all
strategy and the biopsy-none strategy (net benefit 0), so that the text and the figure quote the same
range. No model is refitted and no patient-level data are read.

## Approach

- Read the three arrays of `birads4a.dca` (99 grid points, thresholds 0.01–0.99, step 0.01; the
  script asserts that the grid is equally spaced).
- Determine, at each threshold, whether `net_benefit_model` is simultaneously above
  `net_benefit_all` (biopsy all) and above 0 (biopsy none); assert that the grid points satisfying
  the condition are contiguous.
- Record the number of grid points where `net_benefit_model` equals `net_benefit_all` (0), and the
  values at the four thresholds 0.2 / 0.24 / 0.3 / 0.4.

## Results

- The net benefit of the combined model is simultaneously above "biopsy all" and "biopsy none" at
  **all 68 grid thresholds from 0.01 to 0.68**; from 0.69 onward it is no longer above both.
- Range above "biopsy all": 0.01–0.99 (the entire grid).
- 0.2: 0.120 vs 0.050; 0.3: 0.149 vs −0.086; 0.4: 0.067 vs −0.267.

## Inputs (read-only)

- The aggregate JSON included in `inputs/`: `stratification_4a_reference.json`.
- SHA-256: `052d14ea1f0064638a2e1963fdaaab8ff04f8c508c81a1d2dbceee5ece13578b` (see `source_sha256`
  in the results JSON).

## Outputs

- `results/dca_range_results.json`: the range, the values at each threshold, and the environment
- `SUMMARY.md`: summary of the results
- `run.log`: log of the deposited run

## Reproducing

```
cd dca_range
python dca_range.py
```

This analysis runs out of the box: its only input is the aggregate file in `inputs/`. Runtime
approximately 1 second. Environment: Python 3.12.7, numpy 2.5.2.

## Limitations

- The 4A test subgroup has only 25 lesions and 6 malignancies, so every point on the decision curve
  is very imprecise; the manuscript reports the analysis as exploratory and follows the sample-size
  caveat immediately.
- The conclusion depends on the grid of Fig. 7B (step 0.01); the turning point between thresholds
  0.68 and 0.69 cannot be resolved more finely at this grid step and is not reported.
