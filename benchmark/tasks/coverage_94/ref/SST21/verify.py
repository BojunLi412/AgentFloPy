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


# SST21 verification: Theis solution with superposition for the recovery (plus image wells for the no-flow model
# edges), time-step refinement, grid refinement, the STORAGECOEFFICIENT route, default solver.
from scipy.special import exp1

ref = json.loads((HERE / "answer.json").read_text())
Q, T, S = 600.0, 150.0, 1.2e-3
size, xw = 1830.0, 915.0


def theis(r, t):
    return Q / (4 * np.pi * T) * exp1(r * r * S / (4 * T * t))


def s_img(x, y, t, m=3):
    tot = 0.0
    for i in range(-m, m + 1):
        for j in range(-m, m + 1):
            for xi in (2 * i * size + xw, 2 * i * size - xw):
                for yi in (2 * j * size + xw, 2 * j * size - xw):
                    tot += theis(np.hypot(x - xi, y - yi), t)
    return tot


an = {"drawdown_end_pumping_m": float(theis(90.0, 1.0)),
      "drawdown_end_recovery_m": float(theis(90.0, 2.0) - theis(90.0, 1.0))}
im = {"drawdown_end_pumping_m": float(s_img(1005.0, 915.0, 1.0)),
      "drawdown_end_recovery_m": float(s_img(1005.0, 915.0, 2.0) - s_img(1005.0, 915.0, 1.0))}
drop = lambda r: {k: float(v) for k, v in r.items() if k in ref}
fine_t = model.build_run(TMP / "ft", nstp=400)
alt_t = model.build_run(TMP / "at", nstp=20, tsmult=1.3)
k3 = model.build_run(TMP / "k3", k=3)
sc = model.build_run(TMP / "sc", ss=model.STORATIVITY, storagecoefficient=True)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1, iconvert=1)
rel = lambda r: {k: abs(r[k] / ref[k] - 1) for k in ref}
res = {"reference": ref, "theis_superposition": an, "rel_diff_theis": rel(an),
       "theis_with_image_wells": im, "rel_diff_theis_with_images": rel(im),
       "rel_diff_400_steps_per_period": rel(fine_t), "rel_diff_20_steps_multiplier_1.3": rel(alt_t),
       "rel_diff_grid_x3": rel(k3), "rel_diff_storagecoefficient_option": rel(sc),
       "rel_diff_default_solver": rel(loose), "rel_diff_convertible_cells": rel(conv)}
save(res)
