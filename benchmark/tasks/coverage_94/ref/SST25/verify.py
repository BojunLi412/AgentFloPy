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


# SST25 verification: no exact closed form for a finite source in two dimensions, so grid refinement x3, more
# time steps, a longer run (is the plume steady at 1500 d?), the TVD scheme, default closure; the Domenico-type
# approximation (one-dimensional steady decay profile times the transverse error function) is given for
# orientation only.
from scipy.special import erf

ref = json.loads((HERE / "answer.json").read_text())
v, aL, aT, lam, c0, half = 0.4, 10.0, 0.5, 0.002, 500.0, 27.5
dom = lambda x: float(c0 * np.exp(x / (2 * aL) * (1 - np.sqrt(1 + 4 * lam * aL / v))) * erf(half / (2 * np.sqrt(aT * x))))
approx = {"conc_mw1_mg_per_L": dom(145.0), "conc_mw2_mg_per_L": dom(245.0)}   # distance from the last source column
runs = {"grid_x3": model.build_run(TMP / "a", k=3),
        "600_steps": model.build_run(TMP / "b", nstp=600),
        "75_steps": model.build_run(TMP / "c", nstp=75),
        "run_to_3000_d": model.build_run(TMP / "d", t_end=3000.0, nstp=300),
        "tvd_scheme": model.build_run(TMP / "e", scheme="tvd"),
        "default_closure_bicgstab": model.build_run(TMP / "f", tight=False),
        "xt3d_off": model.build_run(TMP / "g", xt3d_off=True)}
res = {"reference": ref, "domenico_approximation_for_orientation": approx,
       "variants": {n: {k: float(r[k]) for k in ref} for n, r in runs.items()},
       "max_rel_diff": {n: max(abs(r[k] / ref[k] - 1) for k in ref) for n, r in runs.items()}}
save(res)
