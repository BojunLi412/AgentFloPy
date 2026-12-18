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


# SST24 verification: (1) the pre-pumping head is the linear profile between the two fixed heads; (2) the
# drawdown is the response of a point well in a rectangle with zero drawdown west and east and no flow north and
# south: exact eigenfunction series in space with exponential time factors; (3) time-step and grid refinement.
ref = json.loads((HERE / "answer.json").read_text())
Q, T, S, t = 500.0, 100.0, 2.0e-4 * 25.0, 20.0
a, b = 2950.0, 1500.0                    # a between the two fixed-head lines; x measured from the western one
x0, y0, x, y = 1450.0, 775.0, 1650.0, 775.0


def drawdown(nm=600, nn=400):
    m = np.arange(1, nm + 1)[:, None]
    n = np.arange(0, nn)[None, :]
    am, bn = m * np.pi / a, n * np.pi / b
    lam = am**2 + bn**2
    eps = np.where(n == 0, 1.0, 2.0)
    term = (2.0 * eps / (a * b)) * np.sin(am * x0) * np.sin(am * x) * np.cos(bn * y0) * np.cos(bn * y) / lam
    return float(Q / T * np.sum(term * (1.0 - np.exp(-lam * T * t / S))))


s_an = drawdown()
h_pre = 25.0 - 3.0 * x / a
an = {"drawdown_obs_m": s_an, "head_obs_end_m": h_pre - s_an}
runs = {"400_steps": model.build_run(TMP / "a", nstp=400),
        "20_steps_multiplier_1.2": model.build_run(TMP / "b", nstp=20, tsmult=1.2),
        "grid_x3": model.build_run(TMP / "c", k=3),
        "default_solver": model.build_run(TMP / "d", tight=False),
        "convertible_cells": model.build_run(TMP / "e", icelltype=1, iconvert=1)}
res = {"reference": ref, "series_solution": an, "pre_pumping_head_closed_form_m": h_pre,
       "rel_diff_drawdown_series": abs(ref["drawdown_obs_m"] / s_an - 1),
       "abs_diff_head_series_m": abs(ref["head_obs_end_m"] - an["head_obs_end_m"]),
       "variants": {n: {k: float(r[k]) for k in ref} for n, r in runs.items()},
       "rel_diff_drawdown": {n: abs(r["drawdown_obs_m"] / ref["drawdown_obs_m"] - 1) for n, r in runs.items()},
       "abs_diff_head_m": {n: abs(r["head_obs_end_m"] - ref["head_obs_end_m"]) for n, r in runs.items()}}
save(res)
