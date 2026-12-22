# -*- coding: utf-8 -*-
"""calibration_analysis - supplementary analyses computed from the archived locked-model scores and the
de-identified cohort tables; no model retraining.

1. Table 1: distribution of the three model variables that were missing from Table 1
   (shortest diameter, volume, ROI density) in the 341 lesions.
2. BI-RADS 4A: Wilson 95% CIs for the proportions reported for the 4A test subset (malignancy rate,
   lesions below the full-test-set threshold, missed malignant lesions) and the DeLong 95% CI of the
   4A AUC, from the archived test predictions.
3. Calibration: patient-cluster bootstrap 95% CIs for the calibration slopes (and intercept / Brier)
   of the five locked models (and the two combined models in the 4A subset), and calibration of the
   2.5D model on the external BreastDCEDL_AMBL dataset at the three DICOM time points.
Read-only on all inputs; writes only into this folder. No per-lesion output is written.
Run: python calibration_analysis.py
"""
import hashlib
import json
import platform
import sys
import warnings
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.special import logit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.exceptions import ConvergenceWarning

warnings.filterwarnings("ignore", category=ConvergenceWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent  # aggregate reconciliation JSONs live in ./inputs; tables in ../data_deidentified
DATA = HERE.parent / "data_deidentified"  # de-identified tables, available from the corresponding author (see README)
RES = HERE / "results"
SEED, N_BOOT, Z95 = 2024, 2000, 1.959963984540054


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def delong(score, y):
    """AUC and DeLong SE (Sun & Xu 2014); higher score = more malignant."""
    score, y = np.asarray(score, float), np.asarray(y, int)
    pos, neg = score[y == 1], score[y == 0]
    m, n = len(pos), len(neg)

    def midrank(x):
        order = np.argsort(x, kind="mergesort")
        xs = x[order]
        ranks = np.empty(len(x)); i = 0
        while i < len(x):
            j = i
            while j + 1 < len(x) and xs[j + 1] == xs[i]:
                j += 1
            ranks[i:j + 1] = 0.5 * (i + j) + 1
            i = j + 1
        out = np.empty(len(x)); out[order] = ranks
        return out

    tx, ty, tz = midrank(pos), midrank(neg), midrank(np.concatenate([pos, neg]))
    auc = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
    v10 = (tz[:m] - tx) / n
    v01 = 1 - (tz[m:] - ty) / m
    se = float(np.sqrt(np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n))
    return float(auc), se


def wilson(k, n):
    p = k / n
    d = 1 + Z95 ** 2 / n
    c = p + Z95 ** 2 / (2 * n)
    h = Z95 * np.sqrt(p * (1 - p) / n + Z95 ** 2 / (4 * n ** 2))
    return dict(k=int(k), n=int(n), p=float(p), lo=float((c - h) / d), hi=float((c + h) / d))


def cal_stats(yv, pv):
    """Calibration slope and intercept (logistic regression of the outcome on logit p), Brier, 10-bin ECE.
    Same recipe as the calibration of the primary analysis."""
    yv = np.asarray(yv, int)
    pv = np.clip(np.asarray(pv, float), 1e-6, 1 - 1e-6)
    lr = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=10000).fit(logit(pv).reshape(-1, 1), yv)
    slope, intercept = float(lr.coef_[0][0]), float(lr.intercept_[0])
    bins = np.minimum((pv * 10).astype(int), 9)
    ece = sum(abs(pv[bins == k].mean() - yv[bins == k].mean()) * (bins == k).mean()
              for k in range(10) if (bins == k).any())
    return dict(slope=slope, intercept=intercept, brier=float(brier_score_loss(yv, pv)), ece10=float(ece))


def cluster_boot(y, p, patients, b=N_BOOT, seed=SEED):
    """Patient-cluster bootstrap of the calibration statistics (resampling patients with replacement)."""
    y, p, patients = np.asarray(y, int), np.asarray(p, float), np.asarray(patients).astype(str)
    uniq = np.unique(patients)
    idx_by = {u: np.flatnonzero(patients == u) for u in uniq}
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(b):
        samp = rng.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([idx_by[s] for s in samp])
        if y[idx].min() == y[idx].max():
            continue
        rows.append(cal_stats(y[idx], p[idx]))
    a = {k: np.array([r[k] for r in rows]) for k in ("slope", "intercept", "brier", "ece10")}
    out = {"n_boot_valid": len(rows), "n_patients": int(len(uniq))}
    for k, v in a.items():
        out[k] = [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
    return out


# ------------------------------------------------------------------ inputs
mg = pd.read_csv(DATA / "merged_clinical_radiomics_deid.csv", low_memory=True)
co = pd.read_csv(DATA / "cohort_list_deid.csv")
z5 = np.load(DATA / "oof_scores_test70.npz", allow_pickle=True)
cal_ref = json.loads((ROOT / "inputs" / "calibration_reference.json").read_text(encoding="utf-8"))
a4_ref = json.loads((ROOT / "inputs" / "stratification_4a_reference.json").read_text(encoding="utf-8"))
ambl_ref = json.loads((ROOT / "inputs" / "external_transfer_reference.json").read_text(encoding="utf-8"))
ext_files = {a: HERE / "inputs" / ("external_scores_acq%s.npz" % a) for a in ("0", "1", "4")}  # external-set scores: from the corresponding author, not deposited

# ------------------------------------------------------------------ 1. Table 1 distributions
assert len(mg) == 341
lab = mg["label"].astype(int).values
assert (lab == 0).sum() == 227 and (lab == 1).sum() == 114
from scipy import stats  # noqa: E402
t1 = {}
for key, col in (("short", "最短径(mm)"), ("vol", "体积(mm³)"), ("density", "密度")):
    x = pd.to_numeric(mg[col], errors="coerce")
    assert x.notna().all(), col
    b, m_ = x[lab == 0].values, x[lab == 1].values
    p = float(stats.mannwhitneyu(b, m_, alternative="two-sided").pvalue)
    t1[key] = dict(column=col, n=int(len(x)), benign_n=int(len(b)), malignant_n=int(len(m_)),
                   benign_mean=float(b.mean()), benign_sd=float(b.std(ddof=0)),
                   malignant_mean=float(m_.mean()), malignant_sd=float(m_.std(ddof=0)),
                   benign_median=float(np.median(b)), malignant_median=float(np.median(m_)), p=p)

# ------------------------------------------------------------------ test-set alignment (clinical table row order)
split = mg["case_key"].map(co.groupby("case_key")["split"].first())
assert split.notna().all()
te = (split == "test").values
assert int(te.sum()) == 70
y = z5["y_clinical"].astype(int)
assert (mg["label"].values[te].astype(int) == y).all()
assert all((z5[k] == y).all() for k in ("y_radiomics", "y_dl_score", "y_clinical_radiomics", "y_clinical_radiomics_dl_score"))
patients = mg["case_key"].values[te].astype(str)
assert len(set(patients)) == 55
P = {nm: z5[pk].astype(float) for nm, pk in (("clin", "p_clinical"), ("rad", "p_radiomics"), ("dl", "p_dl_score"),
                                               ("cr", "p_clinical_radiomics"), ("crdl", "p_clinical_radiomics_dl_score"))}
bir = mg["BI-RADS分级"].values[te].astype(int)
a4 = bir == 2
assert int(a4.sum()) == 25 and int(y[a4].sum()) == 6 and len(set(patients[a4])) == 23
assert abs(roc_auc_score(y, P["crdl"]) - a4_ref["all_test"]["auc"]) < 1e-9
assert abs(roc_auc_score(y[a4], P["crdl"][a4]) - a4_ref["birads4a"]["auc"]) < 1e-9
assert int((P["crdl"][a4] < 0.3).sum()) == a4_ref["birads4a"]["low_risk"]["0.3"]["avoid"] == 17
assert int(((P["crdl"][a4] < 0.3) & (y[a4] == 1)).sum()) == a4_ref["birads4a"]["low_risk"]["0.3"]["missed_malignant"] == 1

# ------------------------------------------------------------------ 2. BI-RADS 4A: CIs
auc4, se4 = delong(P["crdl"][a4], y[a4])
assert abs(auc4 - a4_ref["birads4a"]["auc"]) < 1e-9
a4_out = dict(n=25, benign=19, malignant=6, auc=auc4, auc_se=se4,
              auc_lo=max(0.0, auc4 - Z95 * se4), auc_hi=min(1.0, auc4 + Z95 * se4),
              wilson=dict(malignancy_rate=wilson(6, 25), below_0_3=wilson(17, 25), missed_0_3=wilson(1, 6),
                          below_0_2=wilson(12, 25), missed_0_2=wilson(1, 6), below_0_4=wilson(20, 25), missed_0_4=wilson(3, 6)))
assert a4_ref["birads4a"]["n"] == 25 and a4_ref["birads4a"]["n_benign"] == 19 and a4_ref["birads4a"]["n_malignant"] == 6
for k, t in (("0.2", "below_0_2"), ("0.3", "below_0_3"), ("0.4", "below_0_4")):
    assert a4_out["wilson"][t]["k"] == a4_ref["birads4a"]["low_risk"][k]["avoid"]
for k, t in (("0.2", "missed_0_2"), ("0.3", "missed_0_3"), ("0.4", "missed_0_4")):
    assert a4_out["wilson"][t]["k"] == a4_ref["birads4a"]["low_risk"][k]["missed_malignant"]

# ------------------------------------------------------------------ 3. calibration: five locked models + 4A combined models
cal_out = {}
for nm in ("clin", "rad", "dl", "cr", "crdl"):
    st = cal_stats(y, P[nm])
    ref = cal_ref[{"clin": "clinical", "rad": "radiomics", "dl": "dl", "cr": "C+R", "crdl": "C+R+DL"}[nm]]["all_test"]
    assert abs(round(st["slope"], 3) - ref["slope"]) < 6e-4 and abs(round(st["intercept"], 3) - ref["intercept"]) < 6e-4
    assert abs(round(st["brier"], 4) - ref["brier"]) < 6e-5 and abs(round(st["ece10"], 4) - ref["ece10"]) < 6e-5
    bt = cluster_boot(y, P[nm], patients)
    cal_out[nm] = dict(n=70, n_pos=24, **st, boot=bt)
for nm, refk in (("cr", "C+R"), ("crdl", "C+R+DL")):
    st = cal_stats(y[a4], P[nm][a4])
    ref = cal_ref[refk]["birads4a"]
    assert abs(round(st["slope"], 2) - ref["slope"]) < 6e-3 and abs(round(st["intercept"], 2) - ref["intercept"]) < 6e-3
    assert abs(round(st["brier"], 4) - ref["brier"]) < 6e-5 and abs(round(st["ece10"], 4) - ref["ece10"]) < 6e-5
    bt = cluster_boot(y[a4], P[nm][a4], patients[a4])
    cal_out[nm + "_4a"] = dict(n=25, n_pos=6, **st, boot=bt)

# ------------------------------------------------------------------ 4. external calibration: 2.5D on BreastDCEDL_AMBL
ext_out = {}
for a in ("0", "1", "4"):
    z = np.load(ext_files[a], allow_pickle=True)
    yv, pv, pts = z["y_true"].astype(int), z["y_proba"].astype(float), z["patients"].astype(str)
    assert len(yv) == 75 and int(yv.sum()) == 43 and len(set(pts)) == 52
    st = cal_stats(yv, pv)
    bt = cluster_boot(yv, pv, pts)
    ext_out[a] = dict(n=75, n_pos=43, n_patients=52, auc=float(roc_auc_score(yv, pv)), **st, boot=bt)
assert abs(ext_out["1"]["auc"] - ambl_ref["ambl_acq1"]["auc"]) < 1e-9

# ------------------------------------------------------------------ save
res = dict(
    experiment="calibration_analysis", run_at=datetime.now().strftime("%Y-%m-%d %H:%M"),
    inputs={p.name: dict(sha256=sha256(p), rows=None) for p in [DATA / "merged_clinical_radiomics_deid.csv", DATA / "cohort_list_deid.csv",
            DATA / "oof_scores_test70.npz", ext_files["0"], ext_files["1"], ext_files["4"]]},
    environment=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                     sklearn=sklearn.__version__),
    design=dict(seed=SEED, n_boot=N_BOOT, ci_proportions="Wilson", ci_auc="DeLong",
                ci_calibration="patient-cluster bootstrap, percentile 95% interval; patients resampled with replacement",
                ece="10 equal-width bins of predicted probability",
                calibration="slope and intercept from logistic regression of the outcome on logit(predicted probability)"),
    table1=t1, a4=a4_out, calibration=cal_out, external=ext_out)
RES.mkdir(exist_ok=True)
(RES / "calibration_analysis_results.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")

# concise CSV of the calibration results
rows = []
for k, v in list(cal_out.items()) + [("ext_acq" + a, x) for a, x in ext_out.items()]:
    rows.append(dict(set=k, n=v["n"], n_pos=v["n_pos"], slope=v["slope"], slope_lo=v["boot"]["slope"][0], slope_hi=v["boot"]["slope"][1],
                     intercept=v["intercept"], brier=v["brier"], ece10=v["ece10"], n_boot=v["boot"]["n_boot_valid"]))
pd.DataFrame(rows).to_csv(RES / "calibration_results.csv", index=False, encoding="utf-8")

print("calibration analysis")
print("Table 1:")
for k, v in t1.items():
    print("  %-8s benign %.2f±%.2f | malignant %.2f±%.2f | P=%.4g" % (k, v["benign_mean"], v["benign_sd"], v["malignant_mean"], v["malignant_sd"], v["p"]))
print("4A: AUC %.3f (%.3f-%.3f) | rate %d/%d %.1f%% (%.1f-%.1f) | below .3 %d/%d %.1f%% (%.1f-%.1f) | missed %d/%d %.1f%% (%.1f-%.1f)" % (
    auc4, a4_out["auc_lo"], a4_out["auc_hi"],
    6, 25, 100 * a4_out["wilson"]["malignancy_rate"]["p"], 100 * a4_out["wilson"]["malignancy_rate"]["lo"], 100 * a4_out["wilson"]["malignancy_rate"]["hi"],
    17, 25, 100 * a4_out["wilson"]["below_0_3"]["p"], 100 * a4_out["wilson"]["below_0_3"]["lo"], 100 * a4_out["wilson"]["below_0_3"]["hi"],
    1, 6, 100 * a4_out["wilson"]["missed_0_3"]["p"], 100 * a4_out["wilson"]["missed_0_3"]["lo"], 100 * a4_out["wilson"]["missed_0_3"]["hi"]))
print("Calibration (slope [95% CI], intercept, Brier, ECE):")
for k, v in list(cal_out.items()) + [("ext_acq" + a, x) for a, x in ext_out.items()]:
    print("  %-8s %.2f [%.2f-%.2f]  %.2f  %.3f  %.3f  (valid boot %d)" % (
        k, v["slope"], v["boot"]["slope"][0], v["boot"]["slope"][1], v["intercept"], v["brier"], v["ece10"], v["boot"]["n_boot_valid"]))
print("saved:", (RES / "calibration_analysis_results.json").relative_to(HERE.parent).as_posix())
