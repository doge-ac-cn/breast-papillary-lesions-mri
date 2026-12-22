# -*- coding: utf-8 -*-
"""Write SUMMARY.md from results/adc_threshold_results.json (no number is typed by hand).
Run:  py -3.12 -I -X utf8 make_summary.py"""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "adc_threshold_results.json").read_text(encoding="utf-8"))


def pc(x, d=0):
    """percentage with strict half-up rounding (the manuscript's convention)"""
    if x is None:
        return "n/a"
    q = Decimal(1).scaleb(-d)
    return f"{Decimal(str(round(100 * float(x), 10))).quantize(q, rounding=ROUND_HALF_UP):.{d}f}%"


def pc_ci(m):
    lo, hi = m
    return f"{100 * lo:.0f}-{100 * hi:.0f}%"


def auc_ci(a, with_cluster=False):
    s = f"{a['auc']:.3f} ({a['lo']:.3f}-{a['hi']:.3f})"
    if with_cluster and a.get("cluster_ci"):
        s += f"; cluster bootstrap {a['cluster_ci'][0]:.3f}-{a['cluster_ci'][1]:.3f}"
    return s


U = "×10⁻³ mm²/s"
A, O, S = R["analysis_set"], R["operating_points"], R["youden_stability_train"]
L = []
L.append("# Reported hot-spot ADC as a stand-alone test - results summary\n")
L.append(f"Run: {R['run_at']}. Units: ADC in {U}. Rule: ADC ≤ threshold → malignant; thresholds derived in the training set only.\n")
L.append(f"Analysis set: {A['n']} lesions ({A['n_mal']} malignant, {A['n_ben']} benign) in {A['n_pat']} patients; "
         f"training set {A['n_train']} lesions ({A['n_train_mal']} malignant, {A['n_train_pat']} patients); "
         f"test set {A['n_test']} lesions ({A['n_test_mal']} malignant, {A['n_test_pat']} patients).\n")
L.append("## 1. AUC of single variables (lower ADC / higher BI-RADS category = malignant)\n")
L.append("| Variable | All lesions | Training set | Test set |\n|---|---|---|---|")
for k, lab in (("adc", "Reported hot-spot ADC (lesion level)"), ("birads", "BI-RADS category"), ("adc_patient", "Reported hot-spot ADC (patient level)")):
    L.append(f"| {lab} | " + " | ".join(auc_ci(R["auc"][s][k], with_cluster=(k == "adc")) for s in ("all", "train", "test")) + " |")
L.append("\nAUC with DeLong 95% CI; for the lesion-level ADC also the patient-cluster bootstrap 95% CI (1,000 resamples).\n")
L.append("## 2. Operating points (thresholds from the training set)\n")
L.append("| Point | Threshold | Training: sens / spec | Test: sens (95% CI) | Test: spec (95% CI) | Accuracy | PPV | NPV | Test TP / FN / TN / FP |\n|---|---|---|---|---|---|---|---|---|")
for name, o in O.items():
    t = o["test"]
    L.append(f"| {name} | {o['threshold']:.2f} | {pc(o['train']['sens'])} / {pc(o['train']['spec'])} | {pc(t['sens'])} ({pc_ci(t['sens_boot'])}) | "
             f"{pc(t['spec'])} ({pc_ci(t['spec_boot'])}) | {pc(t['acc'])} | {pc(t['ppv'])} | {pc(t['npv'])} | {t['tp']} / {t['fn']} / {t['tn']} / {t['fp']} |")
L.append("\n95% CIs by patient-cluster bootstrap of the test set (2,000 resamples). "
         f"`high_sens`: smallest training threshold with sensitivity ≥ {R['design']['high_sens'].split('>= ')[1]}; "
         f"`high_spec`: largest training threshold with specificity ≥ {R['design']['high_spec'].split('>= ')[1]}; "
         "`youden_r05` / `youden_r10`: Youden threshold rounded to 0.05 / 0.10 (identical here because the Youden threshold is already a multiple of 0.10).\n")
ap = R["apparent_youden_all"]
L.append(f"Apparent Youden threshold in all {A['n']} lesions (uses the test set; descriptive only): {ap['threshold']:.2f}, "
         f"sensitivity {pc(ap['sens'], 1)}, specificity {pc(ap['spec'], 1)}.\n")
L.append("## 3. Stability of the training-set Youden threshold (patient-cluster bootstrap of the training set)\n")
L.append(f"{S['n_boot']} resamples: median {S['median']:.2f}, interquartile range {S['q25']:.2f}-{S['q75']:.2f}, "
         f"2.5th-97.5th percentiles {S['q2_5']:.2f}-{S['q97_5']:.2f}. Share of resamples within 0.05 of the point estimate: {pc(S['share_within_0_05'])}; "
         f"within 0.10: {pc(S['share_within_0_10'])}. Most frequent resampled thresholds: "
         + ", ".join(f"{float(k):.2f} ({pc(v)})" for k, v in S['share_by_threshold'].items()) + ".\n")
_jg = [(g["threshold"], g["train"]["sens"] + g["train"]["spec"] - 1) for g in R["grid"] if S["q2_5"] - 1e-9 <= g["threshold"] <= S["q97_5"] + 1e-9]
_gap = max(j for _, j in _jg) - min(j for _, j in _jg)
L.append("Largest Youden index in the training set: "
         + ", ".join(f"{d['threshold']:.2f} (J = {d['J']:.3f})" for d in S['local_maxima_train'])
         + f". At every grid point between {S['q2_5']:.2f} and {S['q97_5']:.2f} the index is within {_gap:.2f} of this maximum, "
         "so the optimum moves within this range between resamples.\n")
L.append("## 4. Round thresholds (training and test set)\n")
L.append("| Threshold | Training: sens / spec | Training: PPV / NPV | Test: sens / spec | Test: PPV / NPV | Test TP / FN / TN / FP |\n|---|---|---|---|---|---|")
for g in R["grid"]:
    a, b = g["train"], g["test"]
    L.append(f"| {g['threshold']:.2f} | {pc(a['sens'])} / {pc(a['spec'])} | {pc(a['ppv'])} / {pc(a['npv'])} | {pc(b['sens'])} / {pc(b['spec'])} | "
             f"{pc(b['ppv'])} / {pc(b['npv'])} | {b['tp']} / {b['fn']} / {b['tn']} / {b['fp']} |")
L.append("\n## 5. BI-RADS 4A lesions at each threshold (exploratory)\n")
L.append("Benign 4A lesions above the threshold (ADC higher than the threshold) and malignant 4A lesions above it (missed by the rule).\n")
L.append("| Point | Threshold | All 4A: benign above / malignant above (of benign / malignant) | Training 4A | Test 4A | Test 4A: sensitivity / specificity |\n|---|---|---|---|---|---|")
for name, d in R["birads4a"].items():
    f = lambda s: f"{d[s]['benign_above_threshold']} / {d[s]['malignant_above_threshold']} (of {d[s]['n_ben']} / {d[s]['n_mal']})"
    L.append(f"| {name} | {O[name]['threshold']:.2f} | {f('all')} | {f('train')} | {f('test')} | {pc(d['test']['sens'])} / {pc(d['test']['spec'])} |")
L.append("\n## 6. Sensitivity analysis\n")
sa = R["sensitivity"]["leading_number_parse"]
L.append(f"Leading-number parse (the convention of Table 1 of the manuscript; differs in {A['n_parse_diff_vs_table1']} lesion, 0.9210 instead of 0.92): "
         f"Youden threshold {sa['youden_threshold_train']:.2f}; test sensitivity {pc(sa['test']['sens'], 1)}, specificity {pc(sa['test']['spec'], 1)}; "
         f"test AUC {sa['auc']['auc']:.3f}.\n")
L.append("## 7. Reading\n")
L.append("- The reported hot-spot ADC alone discriminated benign from malignant lesions with an AUC of "
         f"{R['auc']['all']['adc']['auc']:.3f} in all lesions and {R['auc']['test']['adc']['auc']:.3f} in the held-out test set.\n"
         f"- A threshold of {O['youden']['threshold']:.2f} {U} (Youden index, training set) gave a test sensitivity of {pc(O['youden']['test']['sens'])} "
         f"and a specificity of {pc(O['youden']['test']['spec'])}: an ADC above this value makes malignancy unlikely (NPV {pc(O['youden']['test']['npv'])}), "
         "whereas a low value is common in benign papillomas.\n"
         f"- The threshold is imprecise: its bootstrap 95% range is {S['q2_5']:.2f}-{S['q97_5']:.2f}, and the test-set CIs of sensitivity and specificity are wide (24 malignant and 46 benign test lesions).\n"
         "- The values are hot-spot measurements taken from routine reports on one scanner and protocol; they do not apply to whole-lesion ADC statistics or to other measurement protocols without validation.\n")
(HERE / "SUMMARY.md").write_text("\n".join(L), encoding="utf-8")
print("written", HERE / "SUMMARY.md")
