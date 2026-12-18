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


# SST02 verification: (1) exact series solution for a point well in a square with fixed head on all four sides
# (side 2000 m = distance between the centre lines of the outer ring); (2) grid refinement x3 and x5.
ref = json.loads((HERE / "answer.json").read_text())
Q, T, a = 1200.0, 150.0, 2000.0


def drawdown(x, y, x0=1000.0, y0=1000.0, nterm=4000):
    """Point sink in [0,a]x[0,a], s=0 on the boundary; sine series in y, hyperbolic in x (needs x != x0)."""
    n = np.arange(1, nterm + 1)
    kk = n * np.pi / a
    xl, xg = min(x, x0), max(x, x0)
    # sinh(k xl) sinh(k (a - xg)) / (k sinh(k a)) written with decaying exponentials
    g = (np.exp(-kk * (xg - xl)) * (1 - np.exp(-2 * kk * xl)) * (1 - np.exp(-2 * kk * (a - xg)))
         / (2 * kk * (1 - np.exp(-2 * kk * a))))
    return Q / T * np.sum(2 / a * np.sin(kk * y0) * np.sin(kk * y) * g)


# coordinates relative to the fixed-head square, whose corner is at (50, 50) in grid coordinates
an = {"head_obs_east_m": 50.0 - drawdown(1400.0, 1000.0), "head_obs_north_m": 50.0 - drawdown(1500.0, 1000.0)}
k3 = model.build_run(TMP / "k3", k=3)
k5 = model.build_run(TMP / "k5", k=5)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "series_solution": an,
       "max_abs_diff_series_m": max(abs(ref[k] - an[k]) for k in ref),
       "refined_x3": {k: float(v) for k, v in k3.items()}, "refined_x5": {k: float(v) for k, v in k5.items()},
       "max_abs_diff_refined_x5_m": max(abs(ref[k] - k5[k]) for k in ref),
       "max_abs_diff_default_solver_m": max(abs(ref[k] - loose[k]) for k in ref),
       "max_abs_diff_convertible_cells_m": max(abs(ref[k] - conv[k]) for k in ref)}
save(res)
