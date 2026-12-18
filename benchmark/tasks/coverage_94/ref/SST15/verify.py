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


# SST15 verification: closed form for a step change of head at the edge of a semi-infinite confined aquifer,
# h = h0 + dh * erfc(x / (2 sqrt(T t / S))), x from the centre of the canal cell; time-step and grid refinement.
from scipy.special import erfc

ref = json.loads((HERE / "answer.json").read_text())
T, S, t = 200.0, 5.0e-5 * 20.0, 1.5
ex = lambda x: float(10.0 + 2.0 * erfc(x / (2.0 * np.sqrt(T * t / S))))
an = {"head_300m_m": ex(300.0), "head_600m_m": ex(600.0)}
fine_t = model.build_run(TMP / "ft", nstp=150, tsmult=1.05)
eq_t = model.build_run(TMP / "et", nstp=30, tsmult=1.2)
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1, iconvert=1)
mx = lambda a: max(abs(a[k] - ref[k]) for k in ref)
res = {"reference": ref, "closed_form": an, "max_abs_diff_closed_form_m": mx(an),
       "max_abs_diff_150_steps_m": mx(fine_t), "max_abs_diff_30_steps_multiplier_1.2_m": mx(eq_t),
       "max_abs_diff_grid_x3_m": mx(k3), "max_abs_diff_default_solver_m": mx(loose),
       "max_abs_diff_convertible_cells_m": mx(conv),
       "head_at_far_end_m": "unchanged (erfc(5000 m) = 0)"}
save(res)
