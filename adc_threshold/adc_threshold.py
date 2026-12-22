# -*- coding: utf-8 -*-
"""adc_threshold - the reported hot-spot ADC value as a stand-alone diagnostic test.

Question: can a usable ADC threshold be given for intraductal papillary
lesions, and how far does the single ADC value get on its own?

Design, fixed in this file before the held-out test set was looked at:
  * Analysis set: every lesion with a reported ADC value in the clinical table (the same
    variable that the radiologist assessment model of the manuscript uses), with the
    patient-level training/test split of the main study.
  * Test rule: ADC <= threshold -> malignant.
  * Thresholds are derived in the TRAINING set only and each is applied once to the test set:
      youden      : largest Youden index J = sensitivity + specificity - 1
      high_sens   : smallest threshold with training sensitivity >= 0.95 (fewest missed cancers)
      high_spec   : largest threshold with training specificity >= 0.90 (fewest benign biopsies)
      youden_r05  : Youden threshold rounded to the nearest 0.05
      youden_r10  : Youden threshold rounded to the nearest 0.10
    A whole-cohort (apparent) Youden threshold is also computed; it uses the test lesions and
    is descriptive only.
  * Uncertainty: DeLong CI for AUCs; patient-cluster bootstrap CIs (2,000 resamples of patients,
    seed 2024) for sensitivity, specificity, accuracy, PPV and NPV on the test set, and for the
    stability of the training-set Youden threshold. Wilson CIs are given as well.
Read-only on the input tables. Writes only into this folder. No per-lesion output is written.
Run:  python adc_threshold.py
"""
import hashlib
import json
import platform
import re
import sys
from datetime import datetime
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data_deidentified"  # put the two de-identified CSV tables here (see README, data availability)
RES = HERE / "results"
F_CLIN = DATA / "merged_clinical_radiomics_deid.csv"
F_COHORT = DATA / "cohort_list_deid.csv"
SEED, N_BOOT = 2024, 2000
Z95 = 1.959963984540054
BIR = {0: "2", 1: "3", 2: "4A", 3: "4B", 4: "4C", 5: "5", 6: "6"}
SENS_TARGET, SPEC_TARGET = 0.95, 0.90


# ------------------------------------------------------------------ helpers
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_UNIT = re.compile(r"[×xX*]?10-?\d?mm.*$")  # "×10-3mm2/s", "×10-mm2/s", "10-3mm2/s" (missing ×)


def reported_adc(text):
    """The reported value (x 1e-3 mm2/s). The unit is cut from the first '10..mm' onwards, so
    that 'ADC值0.9210-3mm2/s' reads 0.92 and not 0.9210."""
    s = re.sub(r"\s+", "", str(text))
    s = _UNIT.sub("", s)
    nums = re.findall(r"\d+(?:\.\d+)?", s)
    assert len(nums) == 1, "expected exactly one reported value per lesion"
    return float(nums[0])


def leading_number(text):
    """Parse used for Table 1 of the manuscript (first number of the raw string)."""
    m = re.search(r"(-?\d+\.?\d*)", str(text))
    return float(m.group(1)) if m else np.nan


def midrank(x):
    x = np.asarray(x, float)
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    ranks = np.empty(n)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and xs[j + 1] == xs[i]:
            j += 1
        ranks[i:j + 1] = 0.5 * (i + j) + 1
        i = j + 1
    out = np.empty(n)
    out[order] = ranks
    return out


def delong(score, y):
    """AUC and DeLong standard error (Sun & Xu 2014); higher score = more malignant.
    Returns auc, se, structural components of the positive and of the negative lesions."""
    score = np.asarray(score, float)
    y = np.asarray(y, int)
    pos, neg = score[y == 1], score[y == 0]
    m, n = len(pos), len(neg)
    tx, ty = midrank(pos), midrank(neg)
    tz = midrank(np.concatenate([pos, neg]))
    auc = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
    v10 = (tz[:m] - tx) / n
    v01 = 1 - (tz[m:] - ty) / m
    se = float(np.sqrt(np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n))
    return float(auc), se, v10, v01


def ci_delong(score, y):
    auc, se, _, _ = delong(score, y)
    return dict(auc=auc, se=se, lo=max(0.0, auc - Z95 * se), hi=min(1.0, auc + Z95 * se),
                n=int(len(y)), n_mal=int((np.asarray(y) == 1).sum()))


def counts(y, adc, t):
    mal = adc <= t
    y = np.asarray(y, int)
    return dict(tp=int(((y == 1) & mal).sum()), fn=int(((y == 1) & ~mal).sum()),
                tn=int(((y == 0) & ~mal).sum()), fp=int(((y == 0) & mal).sum()))


def rate(k, n):
    return k / n if n else None


def metrics(c):
    tp, fn, tn, fp = c["tp"], c["fn"], c["tn"], c["fp"]
    sens, spec = rate(tp, tp + fn), rate(tn, tn + fp)
    out = dict(c)
    out.update(n=tp + fn + tn + fp, n_mal=tp + fn, n_ben=tn + fp, sens=sens, spec=spec,
               acc=rate(tp + tn, tp + fn + tn + fp), ppv=rate(tp, tp + fp), npv=rate(tn, tn + fn))
    out["lr_pos"] = sens / (1 - spec) if (sens is not None and spec is not None and spec < 1) else None
    out["lr_neg"] = (1 - sens) / spec if (sens is not None and spec is not None and spec > 0) else None
    return out


def wilson(k, n):
    if n == 0:
        return None, None
    p = k / n
    d = 1 + Z95 ** 2 / n
    c = p + Z95 ** 2 / (2 * n)
    h = Z95 * np.sqrt(p * (1 - p) / n + Z95 ** 2 / (4 * n ** 2))
    return (c - h) / d, (c + h) / d


def youden(y, adc):
    """Largest Youden index; ties go to the larger accuracy, then to the lower threshold."""
    y = np.asarray(y, int)
    best = None
    for t in np.unique(np.asarray(adc, float)):
        c = metrics(counts(y, adc, t))
        key = (c["sens"] + c["spec"] - 1, c["acc"], -t)
        if best is None or key > best[0]:
            best = (key, float(t), c)
    return best[1], best[2]


def round_half_up(x, step):
    return float(Decimal(str(round(float(x), 10))).quantize(Decimal(str(step)), rounding=ROUND_HALF_UP))


def pct(a, q):
    return float(np.percentile(np.asarray(a, float), q))


def cluster_boot_metrics(pat, y, adc, t, idx_sets):
    """Patient-cluster bootstrap of the operating characteristics at a fixed threshold."""
    out = {k: [] for k in ("sens", "spec", "acc", "ppv", "npv")}
    for idx in idx_sets:
        m = metrics(counts(y[idx], adc[idx], t))
        for k in out:
            if m[k] is not None:
                out[k].append(m[k])
    return {k: [pct(v, 2.5), pct(v, 97.5)] for k, v in out.items()}


def r3(x):
    return None if x is None else round(float(x), 4)


# ------------------------------------------------------------------ data
mg = pd.read_csv(F_CLIN, usecols=["case_key", "label", "ADC值", "BI-RADS分级"], low_memory=True)
co = pd.read_csv(F_COHORT, usecols=["case_key", "label", "split"])
assert len(mg) == 341 and len(co) == 341 and mg["ADC值"].notna().all() and mg["ADC值"].astype(str).str.strip().ne("").all()
assert co.groupby("case_key")["split"].nunique().eq(1).all() and co["case_key"].nunique() == 271
split_of = co.groupby("case_key")["split"].first()
assert set(mg["case_key"]) <= set(co["case_key"])

y = mg["label"].astype(int).to_numpy()
adc = np.array([reported_adc(s) for s in mg["ADC值"]])
adc_lead = np.array([leading_number(s) for s in mg["ADC值"]])
bir = mg["BI-RADS分级"].astype(int).to_numpy()
split = mg["case_key"].map(split_of).astype(str).str.lower().to_numpy()
pat = mg["case_key"].astype(str).to_numpy()

assert adc.min() > 0.3 and adc.max() < 3.0
n_parse_diff = int((np.abs(adc - adc_lead) > 1e-9).sum())
assert n_parse_diff == 1 and abs(adc - adc_lead).max() < 0.011  # 'ADC值0.9210-3mm2/s' -> 0.92 vs 0.9210
# the parse difference does not change Table 1 (mean +- SD, 2 decimals)
for lab in (0, 1):
    for f in (np.mean, lambda v: np.std(v, ddof=0)):
        assert f"{f(adc[y == lab]):.2f}" == f"{f(adc_lead[y == lab]):.2f}"

tr, te = split == "train", split == "test"
assert (tr.sum(), te.sum()) == (271, 70)
assert ((y[tr] == 1).sum(), (y[tr] == 0).sum(), (y[te] == 1).sum(), (y[te] == 0).sum()) == (90, 181, 24, 46)
assert len(set(pat[tr])) == 216 and len(set(pat[te])) == 55
assert not (set(pat[tr]) & set(pat[te]))
bir_counts = {BIR[k]: [int(((bir == k) & (y == 0)).sum()), int(((bir == k) & (y == 1)).sum())] for k in sorted(set(bir))}
assert bir_counts["4A"] == [98, 26]

score = -adc  # lower ADC -> more likely malignant


# ------------------------------------------------------------------ 1. AUC of ADC alone
def patient_auc(y_, adc_, pat_):
    """Patient-level AUC: mean ADC of a patient's lesions; a patient is positive if any lesion is."""
    d = pd.DataFrame(dict(p=pat_, y=y_, a=adc_)).groupby("p").agg(y=("y", "max"), a=("a", "mean"))
    return ci_delong(-d["a"].to_numpy(), d["y"].to_numpy())


auc = {}
for nm, m in (("all", np.ones(len(y), bool)), ("train", tr), ("test", te)):
    auc[nm] = dict(
        adc=ci_delong(score[m], y[m]),
        birads=ci_delong(bir[m].astype(float), y[m]),
        adc_patient=patient_auc(y[m], adc[m], pat[m]),
        n=int(m.sum()), n_mal=int(y[m].sum()), n_pat=len(set(pat[m])))
    assert abs(auc[nm]["adc"]["auc"] - roc_auc_score(y[m], -adc[m])) < 1e-12
    assert abs(auc[nm]["birads"]["auc"] - roc_auc_score(y[m], bir[m])) < 1e-12

# ------------------------------------------------------------------ 2. thresholds from the training set
ytr, atr = y[tr], adc[tr]
t_y, c_y = youden(ytr, atr)
cands = np.unique(atr)
rows_tr = [(float(t), metrics(counts(ytr, atr, t))) for t in cands]
t_hs = min(t for t, c in rows_tr if c["sens"] >= SENS_TARGET)
t_hspec = max(t for t, c in rows_tr if c["spec"] >= SPEC_TARGET)
t_all, c_all = youden(y, adc)  # apparent, descriptive

POINTS = [("youden", t_y), ("high_sens", t_hs), ("high_spec", t_hspec),
          ("youden_r05", round_half_up(t_y, 0.05)), ("youden_r10", round_half_up(t_y, 0.10))]

# patient-cluster bootstrap index sets (one seed, reused for every threshold)
rng = np.random.default_rng(SEED)


def boot_sets(pat_local, rng, b=N_BOOT):
    """Local index sets of patient-cluster bootstrap resamples of one split."""
    uniq = np.unique(pat_local)
    idx_by = {p: np.flatnonzero(pat_local == p) for p in uniq}
    return [np.concatenate([idx_by[p] for p in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(b)]


def valid_sets(sets, y_):
    return [s for s in sets if (y_[s] == 1).any() and (y_[s] == 0).any()]


y_te, adc_te = y[te], adc[te]
sets_te = valid_sets(boot_sets(pat[te], rng), y_te)
sets_tr = valid_sets(boot_sets(pat[tr], rng), ytr)

ops = {}
for name, t in POINTS:
    m_tr, m_te = metrics(counts(ytr, atr, t)), metrics(counts(y_te, adc_te, t))
    boot = cluster_boot_metrics(None, y_te, adc_te, t, sets_te)
    ops[name] = dict(
        threshold=t,
        train=dict(m_tr,
                   sens_wilson=list(wilson(m_tr["tp"], m_tr["n_mal"])),
                   spec_wilson=list(wilson(m_tr["tn"], m_tr["n_ben"])),
                   ppv_wilson=list(wilson(m_tr["tp"], m_tr["tp"] + m_tr["fp"])),
                   npv_wilson=list(wilson(m_tr["tn"], m_tr["tn"] + m_tr["fn"]))),
        test=dict(m_te, **{k + "_boot": boot[k] for k in boot},
                  sens_wilson=list(wilson(m_te["tp"], m_te["n_mal"])),
                  spec_wilson=list(wilson(m_te["tn"], m_te["n_ben"])),
                  ppv_wilson=list(wilson(m_te["tp"], m_te["tp"] + m_te["fp"])),
                  npv_wilson=list(wilson(m_te["tn"], m_te["tn"] + m_te["fn"]))))

# ------------------------------------------------------------------ 3. stability of the training Youden threshold
boot_y = np.array([youden(ytr[s], atr[s])[0] for s in sets_tr])
stab = dict(n_boot=len(sets_tr), median=float(np.median(boot_y)), q2_5=pct(boot_y, 2.5), q25=pct(boot_y, 25),
            q75=pct(boot_y, 75), q97_5=pct(boot_y, 97.5), min=float(boot_y.min()), max=float(boot_y.max()),
            share_within_0_05=float((np.abs(boot_y - t_y) <= 0.05 + 1e-9).mean()),
            share_within_0_10=float((np.abs(boot_y - t_y) <= 0.10 + 1e-9).mean()),
            share_by_threshold={float(t): float((boot_y == t).mean()) for t, c in sorted(zip(*np.unique(boot_y, return_counts=True)), key=lambda z: -z[1])[:8]})
# shape of the Youden index in the training set: local maxima within 0.01 of the largest J
_j = [(float(t), c["sens"] + c["spec"] - 1) for t, c in rows_tr]
_maxj = max(j for _, j in _j)
_loc = [(_j[i][0], _j[i][1]) for i in range(len(_j))
        if _j[i][1] >= _maxj - 0.01 and (i == 0 or _j[i][1] > _j[i - 1][1]) and (i == len(_j) - 1 or _j[i][1] >= _j[i + 1][1])]
stab["local_maxima_train"] = [dict(threshold=t, J=round(j, 4)) for t, j in _loc]

# patient-cluster bootstrap CI of the AUC of ADC alone (for comparison with the DeLong CI)
rng2 = np.random.default_rng(SEED)
for nm, m in (("all", np.ones(len(y), bool)), ("train", tr), ("test", te)):
    _a = []
    for s in boot_sets(pat[m], rng2, 1000):
        yy, ss = y[m][s], score[m][s]
        if (yy == 1).any() and (yy == 0).any():
            _a.append(roc_auc_score(yy, ss))
    auc[nm]["adc"]["cluster_ci"] = [pct(_a, 2.5), pct(_a, 97.5)]
    auc[nm]["adc"]["n_boot"] = len(_a)

# ------------------------------------------------------------------ 4. grid of round thresholds (train and test)
grid = []
for t in np.round(np.arange(0.80, 1.6001, 0.05), 2):
    a, b = metrics(counts(ytr, atr, t)), metrics(counts(y[te], adc[te], t))
    grid.append(dict(threshold=float(t), train=a, test=b))

# ------------------------------------------------------------------ 5. BI-RADS 4A subgroup at each threshold (exploratory)
b4 = {}
for name, t in POINTS:
    b4[name] = {}
    for nm, m in (("all", np.ones(len(y), bool)), ("train", tr), ("test", te)):
        mm = m & (bir == 2)
        c = counts(y[mm], adc[mm], t)
        b4[name][nm] = dict(metrics(c), benign_above_threshold=c["tn"], malignant_above_threshold=c["fn"])

# ------------------------------------------------------------------ 6. sensitivity analyses
sens_ana = {}
t_l, _ = youden(ytr, adc_lead[tr])
sens_ana["leading_number_parse"] = dict(youden_threshold_train=t_l, test=metrics(counts(y[te], adc_lead[te], t_l)),
                                        auc=ci_delong(-adc_lead[te], y[te]))

# ------------------------------------------------------------------ save
res = dict(
    experiment="adc_threshold",
    run_at=datetime.now().strftime("%Y-%m-%d %H:%M"),
    design=dict(rule="ADC <= threshold -> malignant", thresholds_from="training set only",
                youden="max J = sens + spec - 1; ties: larger accuracy, then lower threshold",
                high_sens=f"smallest threshold with training sensitivity >= {SENS_TARGET}",
                high_spec=f"largest threshold with training specificity >= {SPEC_TARGET}",
                seed=SEED, n_boot=N_BOOT, ci="DeLong (AUC); patient-cluster bootstrap percentile (operating characteristics); Wilson"),
    inputs={f.name: dict(sha256=sha256(f), rows=len(x)) for f, x in ((F_CLIN, mg), (F_COHORT, co))},
    environment=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                     scipy=scipy.__version__, sklearn=sklearn.__version__),
    analysis_set=dict(n=int(len(y)), n_mal=int(y.sum()), n_ben=int((y == 0).sum()), n_pat=int(len(set(pat))),
                      n_train=int(tr.sum()), n_train_mal=int(y[tr].sum()), n_train_pat=len(set(pat[tr])),
                      n_test=int(te.sum()), n_test_mal=int(y[te].sum()), n_test_pat=len(set(pat[te])),
                      adc_min=float(adc.min()), adc_max=float(adc.max()), adc_median=float(np.median(adc)),
                      n_parse_diff_vs_table1=n_parse_diff, birads_counts_benign_malignant=bir_counts),
    auc=auc, operating_points=ops, youden_stability_train=stab, apparent_youden_all=dict(
        threshold=t_all, **metrics(c_all)),
    grid=grid, birads4a=b4, sensitivity=sens_ana)

RES.mkdir(exist_ok=True)
(RES / "adc_threshold_results.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")

pd.DataFrame([dict(threshold=g["threshold"],
                   **{f"train_{k}": r3(g["train"][k]) for k in ("sens", "spec", "acc", "ppv", "npv", "tp", "fn", "tn", "fp")},
                   **{f"test_{k}": r3(g["test"][k]) for k in ("sens", "spec", "acc", "ppv", "npv", "tp", "fn", "tn", "fp")})
              for g in grid]).to_csv(RES / "threshold_grid.csv", index=False, encoding="utf-8")
pd.DataFrame([dict(point=name, threshold=o["threshold"],
                   **{f"train_{k}": r3(o["train"][k]) for k in ("sens", "spec", "acc", "ppv", "npv", "tp", "fn", "tn", "fp")},
                   **{f"test_{k}": r3(o["test"][k]) for k in ("sens", "spec", "acc", "ppv", "npv", "tp", "fn", "tn", "fp")},
                   **{f"test_{k}_boot_lo": r3(o["test"][k + "_boot"][0]) for k in ("sens", "spec", "acc", "ppv", "npv")},
                   **{f"test_{k}_boot_hi": r3(o["test"][k + "_boot"][1]) for k in ("sens", "spec", "acc", "ppv", "npv")})
              for name, o in ops.items()]).to_csv(RES / "operating_points.csv", index=False, encoding="utf-8")

# ------------------------------------------------------------------ console summary (aggregate numbers only)
print("analysis set: %d lesions (%d malignant) in %d patients; train %d (%d mal), test %d (%d mal)"
      % (len(y), y.sum(), len(set(pat)), tr.sum(), y[tr].sum(), te.sum(), y[te].sum()))
print("ADC range %.2f-%.2f, median %.2f; parse differs from Table 1 parse in %d lesion(s)" % (adc.min(), adc.max(), np.median(adc), n_parse_diff))
print("\nAUC (DeLong 95% CI)          all                 train               test")
for k in ("adc", "birads", "adc_patient"):
    print("  %-11s" % k + "  ".join("%.3f (%.3f-%.3f)  " % (auc[s][k]["auc"], auc[s][k]["lo"], auc[s][k]["hi"]) for s in ("all", "train", "test")))
print("\nOperating points (thresholds from the training set):")
print("  %-11s %5s | train sens spec  ppv  npv | test sens (95%% CI)      spec (95%% CI)      acc   ppv   npv   tp fn tn fp"
      % ("point", "thr"))
for name, o in ops.items():
    a, b = o["train"], o["test"]
    print("  %-11s %5.2f |      %.3f %.3f %.3f %.3f |     %.3f (%.3f-%.3f)  %.3f (%.3f-%.3f)  %.3f %.3f %.3f  %2d %2d %2d %2d"
          % (name, o["threshold"], a["sens"], a["spec"], a["ppv"], a["npv"], b["sens"], *b["sens_boot"], b["spec"], *b["spec_boot"],
             b["acc"], b["ppv"], b["npv"], b["tp"], b["fn"], b["tn"], b["fp"]))
print("\nApparent Youden threshold, all %d lesions: %.2f (sens %.3f, spec %.3f) - descriptive only" % (len(y), t_all, c_all["sens"], c_all["spec"]))
print("Training Youden threshold, patient-cluster bootstrap (%d resamples): median %.2f, 2.5-97.5%% %.2f-%.2f, IQR %.2f-%.2f; "
      "within 0.05 of point estimate in %.0f%%, within 0.10 in %.0f%%"
      % (stab["n_boot"], stab["median"], stab["q2_5"], stab["q97_5"], stab["q25"], stab["q75"],
         100 * stab["share_within_0_05"], 100 * stab["share_within_0_10"]))
print("  most frequent resampled thresholds: " + ", ".join("%.2f (%.0f%%)" % (t, 100 * s) for t, s in stab["share_by_threshold"].items()))
print("  local maxima of J in the training set (within 0.01 of the largest J): " + ", ".join("%.2f (J %.3f)" % (d["threshold"], d["J"]) for d in stab["local_maxima_train"]))
print("  cluster-bootstrap 95%% CI of the AUC of ADC alone: all %.3f-%.3f, train %.3f-%.3f, test %.3f-%.3f"
      % tuple(v for s in ("all", "train", "test") for v in auc[s]["adc"]["cluster_ci"]))
print("\nBI-RADS 4A lesions (exploratory): benign above / malignant above the threshold")
for name, t in POINTS:
    print("  %-11s %.2f  all %d/%d of %d/%d | train %d/%d of %d/%d | test %d/%d of %d/%d"
          % (name, t, *[b4[name][s][k] for s in ("all", "train", "test")
                        for k in ("benign_above_threshold", "malignant_above_threshold", "n_ben", "n_mal")]))
print("\nRound thresholds, test set (sens / spec / ppv / npv):")
print("  " + "  ".join("%.2f %.2f/%.2f/%.2f/%.2f" % (g["threshold"], g["test"]["sens"], g["test"]["spec"], g["test"]["ppv"], g["test"]["npv"])
                        for g in grid if 0.95 <= g["threshold"] <= 1.40))
print("\nSensitivity (leading-number parse): Youden %.2f; test sens %.3f spec %.3f" % (t_l, sens_ana["leading_number_parse"]["test"]["sens"],
                                                                                         sens_ana["leading_number_parse"]["test"]["spec"]))
print("\nsaved:", *[p.relative_to(HERE.parent).as_posix() for p in (RES / "adc_threshold_results.json", RES / "threshold_grid.csv", RES / "operating_points.csv")])
