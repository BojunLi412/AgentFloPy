import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model  # noqa: E402

TMP = HERE / "_tmp"


def save(res):
    shutil.rmtree(TMP, ignore_errors=True)
    (HERE / "verify.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


# SST04 verification: no closed form for a square drain block in a square domain, so grid refinement (x3, x5)
# with the same drain footprint and total conductance, plus the water balance (fixed-head inflow = drain outflow).
ref = json.loads((HERE / "answer.json").read_text())
k3 = model.build_run(TMP / "k3", k=3)
k5 = model.build_run(TMP / "k5", k=5)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
key = "drain_flow_m3_per_d"
# order-of-magnitude check: Thiem flow to an equivalent circle in series with the drain conductance
T, dh = 60.0, 25.0
thiem = dh / (1 / 125.0 + np.log(0.5903 * 960.0 / (0.5903 * 200.0)) / (2 * np.pi * T))
res = {"reference": ref, "refined_x3": float(k3[key]), "refined_x5": float(k5[key]),
       "rel_diff_refined_x3": abs(k3[key] / ref[key] - 1), "rel_diff_refined_x5": abs(k5[key] / ref[key] - 1),
       "rel_diff_default_solver": abs(loose[key] / ref[key] - 1),
       "rel_diff_convertible_cells": abs(conv[key] / ref[key] - 1),
       "thiem_series_estimate_m3_per_d": float(thiem)}
save(res)
