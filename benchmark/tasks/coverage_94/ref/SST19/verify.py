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


# SST19 verification: (1) water balance, mean drawdown = Q t / (S A) exactly; (2) closed form for the late-time
# (pseudo-steady) drawdown in a closed rectangle, s = Q t/(S A) + (Q/T) G(x, y) with G the zero-mean Neumann
# Green's function (double cosine series) and its exponentially decaying transient part; (3) time-step and
# grid refinement.
ref = json.loads((HERE / "answer.json").read_text())
Q, T, S, t = 720.0, 80.0, 5.0e-6 * 40.0, 30.0
a, b = 2000.0, 1500.0
x0, y0 = 475.0, 525.0


def drawdown(x, y, nt=400):
    m = np.arange(0, nt)[:, None]
    n = np.arange(0, nt)[None, :]
    am, bn = m * np.pi / a, n * np.pi / b
    lam = am**2 + bn**2
    lam[0, 0] = 1.0
    eps = np.where(m == 0, 1.0, 2.0) * np.where(n == 0, 1.0, 2.0)
    term = eps * np.cos(am * x0) * np.cos(bn * y0) * np.cos(am * x) * np.cos(bn * y) / (a * b * lam)
    term = term * (1.0 - np.exp(-lam * T * t / S))        # full transient solution
    term[0, 0] = 0.0
    return float(Q * t / (S * a * b) + Q / T * term.sum())


an = {"drawdown_obs_m": drawdown(1475.0, 1025.0), "drawdown_far_corner_m": drawdown(1975.0, 1475.0)}
base = model.build_run(TMP / "b")
fine_t = model.build_run(TMP / "ft", nstp=300)
few_t = model.build_run(TMP / "ct", nstp=10, tsmult=1.5)
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1, iconvert=1)
rel = lambda r: max(abs(r[k] / ref[k] - 1) for k in ref)
res = {"reference": ref, "series_solution": an, "max_rel_diff_series": rel(an),
       "mean_drawdown_model_m": float(base["_mean_dd"]), "mean_drawdown_Qt_over_SA_m": Q * t / (S * a * b),
       "max_rel_diff_300_steps": rel(fine_t), "max_rel_diff_10_steps_multiplier_1.5": rel(few_t),
       "max_rel_diff_grid_x3": rel(k3), "max_rel_diff_default_solver": rel(loose),
       "max_rel_diff_convertible_cells": rel(conv), "min_head_m": float(base["_hmin"])}
save(res)
