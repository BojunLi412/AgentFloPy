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


# SST30 verification: closed form.  A perched canal leaks C (stage - bed bottom) = 4 m3/d per cell whatever the
# head below it; that fixes the Darcy flux, the head under the canal and the velocity for the Ogata-Banks
# solution downstream of the constant-concentration canal cells.  Grid/time refinement, TVD, default closure.
from scipy.special import erfc

ref = json.loads((HERE / "answer.json").read_text())
Kh, b, w, n, aL, c0, x, t = 20.0, 10.0, 10.0, 0.2, 10.0, 1500.0, 300.0, 1500.0
leak = 4.0 * (16.0 - 15.0)                # m3/d per canal cell
q = leak / (b * w)
v = q / n
D = aL * v
ogata = float(c0 * 0.5 * (erfc((x - v * t) / (2 * np.sqrt(D * t))) + np.exp(v * x / D) * erfc((x + v * t) / (2 * np.sqrt(D * t)))))
h_canal = 11.0 + q * 790.0 / Kh
an = {"conc_mw_mg_per_L": ogata, "head_canal_cell_m": h_canal}
runs = {"grid_x3_450_steps": model.build_run(TMP / "a", k=3, nstp=450),
        "600_steps": model.build_run(TMP / "b", nstp=600),
        "75_steps": model.build_run(TMP / "c", nstp=75),
        "tvd_scheme": model.build_run(TMP / "d", scheme="tvd"),
        "default_closure_bicgstab": model.build_run(TMP / "e", tight=False),
        "convertible_cells": model.build_run(TMP / "f", icelltype=1)}
other = {"canal_as_fixed_head_16m": model.build_run(TMP / "g", canal="chd"),
         "riv_with_bed_bottom_set_to_0m": model.build_run(TMP / "h", rbot=0.0)}
res = {"reference": ref, "closed_form": an, "velocity_m_per_d": v,
       "rel_diff_conc_ogata_banks": abs(ref["conc_mw_mg_per_L"] / ogata - 1),
       "abs_diff_head_closed_form_m": abs(ref["head_canal_cell_m"] - h_canal),
       "variants": {nm: {k: float(r[k]) for k in ref} for nm, r in runs.items()},
       "rel_diff_conc": {nm: abs(r["conc_mw_mg_per_L"] / ref["conc_mw_mg_per_L"] - 1) for nm, r in runs.items()},
       "abs_diff_head_m": {nm: abs(r["head_canal_cell_m"] - ref["head_canal_cell_m"]) for nm, r in runs.items()},
       "other_wrong_setups": {nm: {k: float(r[k]) for k in ref} for nm, r in other.items()}}
save(res)
