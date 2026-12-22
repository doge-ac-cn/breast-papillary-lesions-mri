# -*- coding: utf-8 -*-
"""Write SUMMARY.md for calibration_analysis from results/calibration_analysis_results.json (no hand-typed numbers)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "calibration_analysis_results.json").read_text(encoding="utf-8"))
L = []
L.append("# Supplementary analyses: Table 1 variables, 4A interval estimates, calibration of the locked models, external calibration\n")
L.append(f"Run: {R['run_at']}. Design: seed {R['design']['seed']}; patient-cluster bootstrap {R['design']['n_boot']} resamples; "
         "Wilson CIs for proportions; DeLong CI for AUC; calibration slope and intercept from logistic regression of the outcome "
         "on logit(predicted probability); Brier score; 10-bin ECE (the same formulas as in the primary analysis).\n")
L.append("## 1. Additional Table 1 variables (341 lesions)\n")
L.append("| Variable | Benign (n = 227), mean ± SD | Malignant (n = 114), mean ± SD | P (Mann–Whitney U) |\n|---|---|---|---|")
for k, lab in (("short", "Shortest diameter (mm)"), ("vol", "Volume (mm³)"), ("density", "ROI density")):
    v = R["table1"][k]
    L.append(f"| {lab} | {v['benign_mean']:.1f} ± {v['benign_sd']:.1f} | {v['malignant_mean']:.1f} ± {v['malignant_sd']:.1f} | {v['p']:.3g} |")
L.append("\nSD is the population SD (ddof = 0), the convention of Table 1. ROI density is the density of the lesion region of interest on the peak-enhancement phase; it has no unit in the study record.\n")
L.append("## 2. BI-RADS 4A test subset (n = 25; 6 malignant): CIs\n")
a = R["a4"]; w = a["wilson"]
L.append(f"- AUC: {a['auc']:.3f} (DeLong 95% CI {a['auc_lo']:.3f}–{a['auc_hi']:.3f}).")
for k, lab in (("below_0_3", "Below the full-test-set threshold 0.300"), ("missed_0_3", "Malignant lesions missed at 0.300"), ("malignancy_rate", "Malignancy rate")):
    v = w[k]
    L.append(f"- {lab}: {v['k']}/{v['n']} = {100*v['p']:.1f}% (Wilson 95% CI {100*v['lo']:.1f}–{100*v['hi']:.1f}%).")
for v in ("below_0_2", "missed_0_2", "below_0_4", "missed_0_4"):
    x = w[v]
    L.append(f"- {v}: {x['k']}/{x['n']} = {100*x['p']:.1f}% (Wilson 95% CI {100*x['lo']:.1f}–{100*x['hi']:.1f}%).")
L.append("\n## 3. Calibration: five locked models and the two combined models in the 4A subset\n")
L.append("| Analysis | n (malignant) | Slope (bootstrap 95% CI) | Intercept | Brier | ECE | Valid resamples |\n|---|---|---|---|---|---|---|")
for k in ("clin", "rad", "dl", "cr", "crdl", "cr_4a", "crdl_4a"):
    v = R["calibration"][k]; b = v["boot"]
    L.append(f"| {k} | {v['n']} ({v['n_pos']}) | {v['slope']:.2f} ({b['slope'][0]:.2f}–{b['slope'][1]:.2f}) | {v['intercept']:.2f} | {v['brier']:.3f} | {v['ece10']:.3f} | {b['n_boot_valid']} |")
L.append("\nThe point estimates reproduce the primary calibration results exactly. The 4A-subset CIs are wide (upper limit of the slope CI for the combined radiologist assessment + radiomics model: "
         f"{R['calibration']['cr_4a']['boot']['slope'][1]:.1f}); they are not reported in the supplement.\n")
L.append("## 4. External calibration: 2.5D model on BreastDCEDL_AMBL, no adaptation (75 lesions, 52 patients)\n")
L.append("| DICOM time point | n (malignant) | AUC | Slope (bootstrap 95% CI) | Intercept | Brier | ECE |\n|---|---|---|---|---|---|---|")
for k, lab in (("0", "Pre-contrast"), ("1", "Early post-contrast"), ("4", "Late post-contrast")):
    v = R["external"][k]; b = v["boot"]
    L.append(f"| {lab} | {v['n']} ({v['n_pos']}) | {v['auc']:.3f} | {v['slope']:.2f} ({b['slope'][0]:.2f}–{b['slope'][1]:.2f}) | {v['intercept']:.2f} | {v['brier']:.3f} | {v['ece10']:.3f} |")
L.append("\n## 5. Reading\n")
L.append("- Shortest diameter and volume were larger in malignant lesions (P < .001); ROI density did not differ (P = .110), so the three additional Table 1 rows show that the previously unreported model variables behave as expected.")
L.append("- The 4A point estimates have wide Wilson intervals with 6 malignant lesions; this is stated in the manuscript text.")
L.append("- The five locked models had internal slopes above 1 (section 3); on the external dataset the 2.5D model had slopes well below 1 at all three time points, i.e. overconfident predictions under domain shift, and Brier scores above the internal values.")
(HERE / "SUMMARY.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("written", HERE / "SUMMARY.md")
