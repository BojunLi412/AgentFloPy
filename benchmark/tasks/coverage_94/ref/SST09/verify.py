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


# SST09 verification: exact double sine series for uniform recharge on a rectangle inside a rectangle with fixed
# head on all sides (875 m x 575 m between the centre lines of the outer ring), and grid refinement x3.
ref = json.loads((HERE / "answer.json").read_text())
T, N, a, b = 150.0, 0.02, 875.0, 575.0
x1, x2 = 300.0 - 12.5, 600.0 - 12.5        # basin edges measured from the fixed-head line in the west
y1, y2 = 200.0 - 12.5, 400.0 - 12.5        # measured from the fixed-head line in the north


def mound(x, y, nt=600):
    m = np.arange(1, nt + 1)[:, None]
    n = np.arange(1, nt + 1)[None, :]
    am, bn = m * np.pi / a, n * np.pi / b
    fm = (np.cos(am * x1) - np.cos(am * x2)) / am          # integral of sin over the basin
    fn = (np.cos(bn * y1) - np.cos(bn * y2)) / bn
    return float(np.sum(4 * N / (a * b * T) * fm * fn * np.sin(am * x) * np.sin(bn * y) / (am**2 + bn**2)))


an = {"head_basin_centre_m": 20.0 + mound(437.5 - 12.5, 600.0 - 312.5 - 12.5),
      "head_outside_m": 20.0 + mound(687.5 - 12.5, 600.0 - 312.5 - 12.5)}
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "series_solution": an,
       "max_abs_diff_series_m": max(abs(ref[k] - an[k]) for k in ref),
       "refined_x3": {k: float(v) for k, v in k3.items()},
       "max_abs_diff_refined_x3_m": max(abs(ref[k] - k3[k]) for k in ref),
       "max_abs_diff_default_solver_m": max(abs(ref[k] - loose[k]) for k in ref),
       "max_abs_diff_convertible_cells_m": max(abs(ref[k] - conv[k]) for k in ref)}
save(res)
