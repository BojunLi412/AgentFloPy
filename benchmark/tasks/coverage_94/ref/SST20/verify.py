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


# SST20 verification: (1) the southern half is not influenced by the well only through the river, so compare
# with the closed form of the well-free problem (uniform from west to east) to see the size of the well effect;
# (2) water balance, river gain = recharge - pumping; (3) grid refinement x3; default solver.
ref = json.loads((HERE / "answer.json").read_text())
base = model.build_run(TMP / "b")
T, N, d, C = 300.0, 0.0005, 100.0, model.conductance()
# without the well: per column, recharge of 25 cells leaves through one river cell; row 23 is 10 rows south of it
h_riv = 30.0 + N * d * d * 25 / C
h23 = h_riv + sum(N * d * d * (12 - i) / T for i in range(0, 10))    # interface i carries the recharge of 12-i rows
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
mx = lambda r: max(abs(r[k] - ref[k]) for k in ref)
res = {"reference": ref, "conductance_m2_per_d": C,
       "river_gain_model_m3_per_d": float(base["_river_gain"]), "recharge_minus_pumping_m3_per_d": N * 7.5e6 - 800.0,
       "no_well_closed_form_head_row23_m": h23,
       "refined_x3": {k: float(v) for k, v in k3.items() if k in ref}, "max_abs_diff_refined_x3_m": mx(k3),
       "max_abs_diff_default_solver_m": mx(loose), "max_abs_diff_convertible_cells_m": mx(conv),
       "min_head_m": float(base["_hmin"])}
save(res)
