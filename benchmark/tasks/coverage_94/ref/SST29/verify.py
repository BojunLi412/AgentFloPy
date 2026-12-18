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


# SST29 verification: (1) semi-analytical travel time, the velocity along the line from well to canal from the
# exact series solution for a point well in a rectangle (fixed head on the canal line x = 1210 m, no flow on the
# other three sides), integrated numerically from x = 930 m to x = 1200 m; (2) the half-plane formula with one
# image well, for orientation; (3) grid refinement x3 and x5; (4) default solver; (5) EXTEND_TRACKING with a
# 1-day period gives the same time.
from scipy.integrate import quad

ref = json.loads((HERE / "answer.json").read_text())
key = "travel_time_d"
Q, K, bth, n = 500.0, 10.0, 20.0, 0.3
T = K * bth
a, b = 1210.0, 820.0                     # x from the western no-flow edge to the canal line; y extent
x0, y0 = 910.0, 410.0


def dgdx(x, kk):
    """d/dx of the x-part of the Green's function for no flow at x=0 and fixed head at x=a, for x > x0."""
    if kk == 0.0:
        return -1.0                      # g = a - x for x > x0
    # g = cosh(k x0) sinh(k (a - x)) / (k cosh(k a));  dg/dx = -cosh(k x0) cosh(k (a - x)) / cosh(k a)
    return -(np.exp(-kk * (x - x0)) * (1 + np.exp(-2 * kk * x0)) * (1 + np.exp(-2 * kk * (a - x)))
             / (2 * (1 + np.exp(-2 * kk * a))))


def velocity(x, nterm=3000):
    """Seepage velocity in +x on the line y = y0 (head rise = Q/T * G for injection)."""
    tot = dgdx(x, 0.0) / b
    nn = np.arange(1, nterm + 1)
    kk = nn * np.pi / b
    tot += np.sum(2 / b * np.cos(kk * y0) ** 2 * np.array([dgdx(x, k_) for k_ in kk]))
    dhdx = Q / T * tot
    return -K * dhdx / n


t_series, _ = quad(lambda x: 1.0 / velocity(x), 930.0, 1200.0, limit=200)
d = 300.0                                 # well to canal line
prim = lambda r: r * r / 2 - r**3 / (6 * d)
t_half_plane = 2 * np.pi * n * bth / Q * (prim(290.0) - prim(20.0))
k3 = model.build_run(TMP / "a", k=3)
k5 = model.build_run(TMP / "b", k=5)
loose = model.build_run(TMP / "c", tight=False)
ext = model.build_run(TMP / "d", perlen=1.0, extend=True)
res = {"reference": ref, "series_velocity_integration_d": float(t_series),
       "rel_diff_series": abs(ref[key] / t_series - 1),
       "half_plane_one_image_for_orientation_d": float(t_half_plane),
       "grid_x3_d": k3[key], "grid_x5_d": k5[key],
       "rel_diff_grid_x3": abs(k3[key] / ref[key] - 1), "rel_diff_grid_x5": abs(k5[key] / ref[key] - 1),
       "rel_diff_default_solver": abs(loose[key] / ref[key] - 1),
       "one_day_period_with_extend_tracking_d": ext[key]}
save(res)
