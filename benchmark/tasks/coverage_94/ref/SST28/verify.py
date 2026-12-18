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


# SST28 verification: no closed form for the concentration in a pumped cell, so grid refinement x3 with the TVD
# scheme and 4.5 times more time steps (the most accurate run), the same with upstream weighting, more time steps,
# and default closure.  For orientation: the advective travel time along the centre line from trench to well,
# t = integral of dr / (v0 + A / r).
# Added after the second review: all eight combinations of the documented advection schemes (upstream, UTVD, TVD,
# central) with the dispersion formulation (XT3D, the default, or XT3D_OFF) on the stated grid, and the schemes on
# the x3 grid.  The request now states "upstream" and "default dispersion formulation (XT3D)".
ref = json.loads((HERE / "answer.json").read_text())
key = "conc_well_mg_per_L"
v0, A, L = 12.0 * 0.005 / 0.25, 60.0 / (2 * np.pi * 0.25 * 10.0), 300.0
t_adv = L / v0 - A / v0**2 * np.log((v0 * L + A) / A)
runs = {"grid_x3_tvd_472_steps": model.build_run(TMP / "a", k=3, scheme="tvd", nstp=472)[key],
        "grid_x3_upstream_315_steps": model.build_run(TMP / "b", k=3, nstp=315)[key],
        "tvd_scheme": model.build_run(TMP / "c", scheme="tvd")[key],
        "420_steps": model.build_run(TMP / "d", nstp=420)[key],
        "default_closure_bicgstab": model.build_run(TMP / "e", tight=False)[key],
        "convertible_cells": model.build_run(TMP / "f", icelltype=1)[key]}
other = {"no_well": model.build_run(TMP / "g", q=0.0)[key]}
matrix = {}
for scheme in ("upstream", "utvd", "tvd", "central"):
    for off in (False, True):
        c = float(model.build_run(TMP / "m", scheme=scheme, xt3d_off=off)[key])
        matrix[f"{scheme}/{'xt3d_off' if off else 'xt3d'}"] = {"mg_per_L": c, "rel_diff": c / ref[key] - 1}
x3 = {s_: float(model.build_run(TMP / "n", k=3, scheme=s_, nstp=315)[key]) for s_ in ("upstream", "tvd", "central")}
res = {"reference": ref, "advective_travel_time_trench_to_well_d": float(t_adv),
       "advective_travel_time_without_well_d": L / v0,
       "variants_mg_per_L": {k: float(v_) for k, v_ in runs.items()},
       "rel_diff_variants": {k: abs(v_ / ref[key] - 1) for k, v_ in runs.items()},
       "other_setups_mg_per_L": {k: float(v_) for k, v_ in other.items()},
       "scheme_and_dispersion_formulation_on_stated_grid": matrix,
       "schemes_on_grid_x3_315_steps_mg_per_L": x3}
save(res)
