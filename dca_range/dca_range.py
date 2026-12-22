# -*- coding: utf-8 -*-
"""Threshold range of the BI-RADS 4A decision curve (Fig. 7B of the manuscript).

The decision curve of the manuscript is drawn from three aggregate arrays - 'thresholds', 'net_benefit_model'
and 'net_benefit_all' - stored in inputs/stratification_4a_reference.json (key birads4a.dca). This script reads
those arrays and reports the range of thresholds at which the combined model's net benefit exceeds both the
biopsy-all strategy (net_benefit_all) and the biopsy-none strategy (net benefit 0), so that text and figure
quote the same range. No model is refitted, no patient-level data are read, and nothing else is recomputed."""
import datetime
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
SRC = HERE / "inputs" / "stratification_4a_reference.json"  # aggregate DCA arrays (included in this repository)
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

a = json.loads(SRC.read_text(encoding="utf-8"))["birads4a"]
d = a["dca"]
th = np.array(d["thresholds"], dtype=float)
nb = np.array(d["net_benefit_model"], dtype=float)
na = np.array(d["net_benefit_all"], dtype=float)
assert len(th) == len(nb) == len(na) and len(th) > 2, "array lengths differ"
steps = np.unique(np.round(np.diff(th), 6))
assert len(steps) == 1, f"threshold grid is not uniform: {steps}"

better = (nb > na) & (nb > 0)
idx = np.flatnonzero(better)
assert idx.size > 0 and np.array_equal(idx, np.arange(idx[0], idx[-1] + 1)), "range with net benefit above both strategies is not contiguous"
above_all = np.flatnonzero(nb > na)
positive = np.flatnonzero(nb > 0)
first_zero = int(np.flatnonzero(nb <= 0)[0]) if (nb <= 0).any() else None


def at(t):
    i = int(np.argmin(np.abs(th - t)))
    assert abs(th[i] - t) < 1e-9, t
    return {"threshold": float(th[i]), "net_benefit_model": float(nb[i]), "net_benefit_all": float(na[i])}


res = {
    "run_at": datetime.datetime.now().isoformat(timespec="seconds"),
    "purpose": "threshold range in which the BI-RADS 4A net benefit of the combined model exceeds biopsy-all and biopsy-none (Fig. 7B)",
    "source_file": SRC.relative_to(HERE).as_posix(),  # aggregate reference arrays (included in this repository)
    "source_sha256": hashlib.sha256(SRC.read_bytes()).hexdigest(),
    "arrays": ["thresholds", "net_benefit_model", "net_benefit_all"],
    "grid": {"n": int(len(th)), "first": float(th[0]), "last": float(th[-1]), "step": float(steps[0])},
    "range": {
        "lo": float(th[idx[0]]),
        "hi": float(th[idx[-1]]),
        "n_grid_points": int(idx.size),
        "contiguous": True,
        "lo_fmt": f"{th[idx[0]]:.2f}",
        "hi_fmt": f"{th[idx[-1]]:.2f}",
    },
    "above_biopsy_all": {"lo": float(th[above_all[0]]), "hi": float(th[above_all[-1]])},
    "above_biopsy_none": {"lo": float(th[positive[0]]), "hi": float(th[positive[-1]]),
                          "first_threshold_without_benefit": None if first_zero is None else float(th[first_zero])},
    "ties_with_biopsy_all": int(((nb == na) & (nb > 0)).sum()),
    "values": {"t_0_2": at(0.2), "t_0_3": at(0.3), "t_0_4": at(0.4), "t_0_24": at(0.24)},
    "max_net_benefit_model": {"threshold": float(th[int(np.argmax(nb))]), "value": float(nb.max())},
    "environment": {"python": platform.python_version(), "numpy": np.__version__},
    "note": ("The model's net benefit is above both strategies at every grid threshold from lo to hi. With 6 malignant "
             "lesions in the 4A test subset the curve is imprecise; the manuscript reports the analysis as exploratory."),
}
(OUT / "dca_range_results.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps({k: res[k] for k in ("grid", "range", "above_biopsy_all", "above_biopsy_none", "ties_with_biopsy_all")}, indent=1))
print("values:", json.dumps(res["values"]))
print("max:", res["max_net_benefit_model"])
print("written", (OUT / "dca_range_results.json").relative_to(HERE.parent).as_posix())
