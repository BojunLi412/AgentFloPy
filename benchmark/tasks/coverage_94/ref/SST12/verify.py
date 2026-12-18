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


# SST12 verification: (1) without the well the problem is one-dimensional and has a closed form (aquifer and
# riverbed resistances in series); (2) water balance with the well; (3) grid refinement x3; (4) default solver.
ref = json.loads((HERE / "answer.json").read_text())
T = model.K_MD * 30.0
no_well = model.build_run(TMP / "nw", q=0.0)
gain_1d = 21 * (26.0 - 20.0) / (2900.0 / (T * 100.0) + 1.0 / 800.0)
head_1d = 20.0 + gain_1d / 21 / 800.0 + gain_1d / 21 * 300.0 / (T * 100.0)
# with the well: the share of the pumped water taken from the river depends only on the well's distance from the
# river (the domain is uniform from north to south), so the river gain has a closed form as well
r_east = 2200.0 / (T * 100.0)                       # well column to the fixed-head column, per 100 m of width
r_all = 2900.0 / (T * 100.0) + 1.0 / 800.0
gain_well = gain_1d - 1500.0 * r_east / r_all
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref,
       "no_well_model": {k: float(v) for k, v in no_well.items()},
       "no_well_closed_form": {"river_gain_m3_per_d": gain_1d, "head_obs_m": head_1d},
       "with_well_closed_form_river_gain_m3_per_d": gain_well,
       "rel_diff_gain_closed_form": abs(ref["river_gain_m3_per_d"] / gain_well - 1),
       "refined_x3": {k: float(v) for k, v in k3.items()},
       "rel_diff_gain_refined_x3": abs(k3["river_gain_m3_per_d"] / ref["river_gain_m3_per_d"] - 1),
       "abs_diff_head_refined_x3_m": abs(k3["head_obs_m"] - ref["head_obs_m"]),
       "rel_diff_gain_default_solver": abs(loose["river_gain_m3_per_d"] / ref["river_gain_m3_per_d"] - 1),
       "abs_diff_head_default_solver_m": abs(loose["head_obs_m"] - ref["head_obs_m"]),
       "abs_diff_head_convertible_cells_m": abs(conv["head_obs_m"] - ref["head_obs_m"]),
       "min_head_m": float(model.build_run(TMP / "m")["_hmin"])}
save(res)
