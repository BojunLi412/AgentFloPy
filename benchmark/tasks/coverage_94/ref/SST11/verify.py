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


# SST11 verification: Theis solution (the cone does not reach the model edges in 2 days: image wells checked),
# time-step refinement, grid refinement, default solver settings.
from scipy.special import exp1

ref = json.loads((HERE / "answer.json").read_text())
Q, T, S, t = 432.0, 100.0, 2.0e-3, 2.0


def theis(r):
    return Q / (4 * np.pi * T) * exp1(r * r * S / (4 * T * t))


def with_images(x, y, x0=637.5, y0=637.5, size=1275.0, m=3):
    s = 0.0
    for i in range(-m, m + 1):
        for j in range(-m, m + 1):
            for xi in (2 * i * size + x0, 2 * i * size - x0):
                for yi in (2 * j * size + y0, 2 * j * size - y0):
                    s += theis(np.hypot(x - xi, y - yi))
    return s


an = {"drawdown_100m_m": theis(100.0), "drawdown_200m_m": theis(200.0)}
im = {"drawdown_100m_m": with_images(737.5, 637.5), "drawdown_200m_m": with_images(837.5, 637.5)}
fine_t = model.build_run(TMP / "ft", nstp=600, tsmult=1.0)
coarse_t = model.build_run(TMP / "ct", nstp=30, tsmult=1.2)
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1, iconvert=1)
rel = lambda a: max(abs(a[k] / ref[k] - 1) for k in ref)
res = {"reference": ref, "theis": {k: float(v) for k, v in an.items()},
       "theis_with_no_flow_edges_as_images": {k: float(v) for k, v in im.items()},
       "max_rel_diff_theis": rel(an), "max_rel_diff_theis_with_images": rel(im),
       "max_rel_diff_600_steps": rel(fine_t), "max_rel_diff_30_steps_multiplier_1.2": rel(coarse_t),
       "max_rel_diff_grid_x3": rel(k3), "max_rel_diff_default_solver": rel(loose),
       "max_rel_diff_convertible_cells": rel(conv)}
save(res)
