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


# SST17 verification: exact series solution for a point well in a rectangle with a fixed head on the western
# side and no flow on the other three sides; grid refinement x3; the image-well formula for an infinite
# half-plane is given for orientation only (the no-flow edges add to it).
ref = json.loads((HERE / "answer.json").read_text())
Q, T = 1200.0, 240.0
a, b = 2000.0 - 25.0, 1500.0             # x from the fixed-head line (x = 25 m in grid coordinates)
x0, y0 = 425.0 - 25.0, 775.0


def g_dn(x, kk):                          # fixed head at x=0, no flow at x=a
    xl, xg = min(x, x0), max(x, x0)
    if kk == 0.0:
        return xl
    return (np.exp(-kk * (xg - xl)) * (1 - np.exp(-2 * kk * xl)) * (1 + np.exp(-2 * kk * (a - xg)))
            / (2 * kk * (1 + np.exp(-2 * kk * a))))


def drawdown(x, y, nterm=4000):
    tot = g_dn(x, 0.0) / b
    for n in range(1, nterm + 1):
        kk = n * np.pi / b
        tot += 2 / b * np.cos(kk * y0) * np.cos(kk * y) * g_dn(x, kk)
    return float(Q / T * tot)


an = {"drawdown_river_side_m": drawdown(200.0, 775.0), "drawdown_land_side_m": drawdown(600.0, 775.0)}
half_plane = {"drawdown_river_side_m": Q / (4 * np.pi * T) * np.log(600.0**2 / 200.0**2),
              "drawdown_land_side_m": Q / (4 * np.pi * T) * np.log(1000.0**2 / 200.0**2)}
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
rel = lambda r: max(abs(r[k] / ref[k] - 1) for k in ref)
res = {"reference": ref, "series_solution": an, "max_rel_diff_series": rel(an),
       "image_well_half_plane_for_orientation": half_plane,
       "refined_x3": {k: float(v) for k, v in k3.items() if k in ref}, "max_rel_diff_refined_x3": rel(k3),
       "max_rel_diff_default_solver": rel(loose), "max_rel_diff_convertible_cells": rel(conv)}
save(res)
