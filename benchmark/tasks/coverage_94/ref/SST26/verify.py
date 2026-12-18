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


# SST26 verification: closed form.  With recharge N on a strip that starts at a divide, the Darcy flux at distance
# x from the divide is N x / b, the velocity N x / (n b), so t = (n b / N) ln(x1 / x0).
ref = json.loads((HERE / "answer.json").read_text())
n, b, N, x0, x1 = 0.25, 10.0, 0.0005, 290.0, 980.0
an = n * b / N * np.log(x1 / x0)
long_period = model.build_run(TMP / "a", extend=False, perlen=20000.0)
k3 = model.build_run(TMP / "b", k=3)
loose = model.build_run(TMP / "c", tight=False)
key = "travel_time_d"
res = {"reference": ref, "closed_form_d": float(an), "rel_diff_closed_form": abs(ref[key] / an - 1),
       "long_stress_period_without_extend_tracking_d": long_period[key],
       "grid_x3_time_to_x980_note": "refined grid ends tracking at x = 986.67 m (first refined river cell)",
       "grid_x3_d": k3[key], "grid_x3_closed_form_to_x986.67_d": float(n * b / N * np.log((980.0 + 20.0 / 3) / x0)),
       "rel_diff_default_solver": abs(loose[key] / ref[key] - 1)}
save(res)
