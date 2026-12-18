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


# SST08 verification: exact series solution (point wells in a rectangle, fixed head west and east, no flow
# north and south, plus the linear regional head) and grid refinement x3.
ref = json.loads((HERE / "answer.json").read_text())
T, a, b = 300.0, 2000.0, 1550.0            # a: between the centre lines of the two fixed-head columns
wells = [(700.0, 775.0, 600.0), (1300.0, 775.0, 900.0)]   # x measured from the western fixed-head line


def g_dd(x, x0, kk):                        # x-part, fixed head at x=0 and x=a
    xl, xg = min(x, x0), max(x, x0)
    if kk == 0.0:
        return xl * (a - xg) / a
    return (np.exp(-kk * (xg - xl)) * (1 - np.exp(-2 * kk * xl)) * (1 - np.exp(-2 * kk * (a - xg)))
            / (2 * kk * (1 - np.exp(-2 * kk * a))))


def drawdown(x, y, nterm=3000):
    s = 0.0
    for x0, y0, q in wells:
        tot = g_dd(x, x0, 0.0) / b          # n = 0 term of the cosine series in y
        for n in range(1, nterm + 1):
            kk = n * np.pi / b
            tot += 2 / b * np.cos(kk * y0) * np.cos(kk * y) * g_dd(x, x0, kk)
        s += q / T * tot
    return s


def head(x, y):
    return 40.0 - 4.0 * x / a - drawdown(x, y)


an = {"head_between_wells_m": head(1000.0, 775.0), "head_north_obs_m": head(1000.0, 1275.0)}
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "series_solution": {k: float(v) for k, v in an.items()},
       "max_abs_diff_series_m": max(abs(ref[k] - an[k]) for k in ref),
       "refined_x3": {k: float(v) for k, v in k3.items()},
       "max_abs_diff_refined_x3_m": max(abs(ref[k] - k3[k]) for k in ref),
       "max_abs_diff_default_solver_m": max(abs(ref[k] - loose[k]) for k in ref),
       "max_abs_diff_convertible_cells_m": max(abs(ref[k] - conv[k]) for k in ref)}
save(res)
