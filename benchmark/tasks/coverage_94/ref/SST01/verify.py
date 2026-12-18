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


# SST01 verification: closed-form parabola between two fixed heads with uniform recharge.
ref = json.loads((HERE / "answer.json").read_text())
T, N, L, h1, h2 = 8.0 * 20.0, 0.0005, 2000.0, 16.0, 13.0


def exact(x):                       # x measured from the centre of column 1
    return h1 + (h2 - h1) * x / L + N / (2 * T) * x * (L - x)


an = {"head_col11_m": exact(500.0), "head_col31_m": exact(1500.0)}
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "closed_form": an,
       "max_abs_diff_closed_form_m": max(abs(ref[k] - an[k]) for k in ref),
       "default_solver_settings": {k: float(v) for k, v in loose.items()},
       "max_abs_diff_default_solver_m": max(abs(ref[k] - loose[k]) for k in ref),
       "max_abs_diff_convertible_cells_m": max(abs(ref[k] - conv[k]) for k in ref)}
save(res)
