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


# SST23 verification: no closed form for a pumped aquifer under a draining water-table aquifer, so (1) grid
# refinement x3 with 4 times more time steps, (2) time-step refinement, (3) the water balance of the closed
# system: pumped volume = specific-yield release + confined release, (4) for orientation the steady leaky-aquifer
# (de Glee) drawdown for a fixed water table plus the modelled water-table drawdown at the same place,
# (5) settings the text does not ask for.
from scipy.special import k0

ref = json.loads((HERE / "answer.json").read_text())
base = model.build_run(TMP / "b")
Q, T, area = 800.0, 10.0 * 20.0, 1950.0 * 1950.0
c = 7.5 / 5.0 + 5.0 / 0.01 + 10.0 / 10.0                 # vertical resistance between the centres of layers 1 and 3
B = np.sqrt(T * c)
glee = {"drawdown_150m_m": float(Q / (2 * np.pi * T) * k0(150.0 / B)), "drawdown_300m_m": float(Q / (2 * np.pi * T) * k0(300.0 / B))}
plus_wt = {"drawdown_150m_m": glee["drawdown_150m_m"] + float(base["_dd_water_table_150m"]),
           "drawdown_300m_m": glee["drawdown_300m_m"] + float(base["_dd_water_table_300m"])}
m1 = float(base["_dd_water_table_mean"])
m2, m3 = (float(x) for x in base["_dd_mean_layers_2_3"])
released = area * (0.1 * m1 + 1e-5 * (15.0 - 1.0) * m1 + 1e-5 * 5.0 * m2 + 1e-5 * 20.0 * m3)
runs = {"grid_x3_160_steps": model.build_run(TMP / "a", k=3, nstp=160),
        "400_steps": model.build_run(TMP / "c", nstp=400),
        "20_steps_multiplier_1.2": model.build_run(TMP / "d", nstp=20, tsmult=1.2),
        "newton": model.build_run(TMP / "e", newton=True),
        "default_solver": model.build_run(TMP / "f", tight=False),
        "all_layers_constant_thickness_icelltype_0": model.build_run(TMP / "g", icelltype=(0, 0, 0)),
        "all_layers_convertible": model.build_run(TMP / "h", iconvert=(1, 1, 1), icelltype=(1, 1, 1))}
res = {"reference": ref,
       "variants": {n: {k: float(r[k]) for k in ref} for n, r in runs.items()},
       "max_rel_diff": {n: max(abs(r[k] / ref[k] - 1) for k in ref) for n, r in runs.items()},
       "pumped_volume_m3": Q * 10.0, "storage_release_from_mean_drawdowns_m3": released,
       "mean_water_table_drawdown_m": m1, "max_water_table_drawdown_m": float(base["_dd_water_table_max"]),
       "leakage_factor_B_m": float(B), "de_glee_fixed_water_table": glee,
       "de_glee_plus_local_water_table_drawdown": plus_wt}
save(res)
