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


# SST27 verification: closed form.  Flow per 10 m of width from aquifer and estuary-bed resistances in series;
# Ogata-Banks solution downstream of the constant-concentration column; grid/time refinement; TVD; default closure.
from scipy.special import erfc

ref = json.loads((HERE / "answer.json").read_text())
key = "conc_mw_mg_per_L"
Kh, b, w, n, aL, c0, x, t = 15.0, 10.0, 10.0, 0.25, 10.0, 250.0, 300.0, 2000.0


def ogata(v):
    D = aL * v
    return float(c0 * 0.5 * (erfc((x - v * t) / (2 * np.sqrt(D * t))) + np.exp(v * x / D) * erfc((x + v * t) / (2 * np.sqrt(D * t)))))


q_ghb = 4.0 / (990.0 / (Kh * b * w) + 1.0 / 2.5)            # m3/d per row
v_ghb = q_ghb / (b * w) / n
v_chd = 4.0 / (990.0 / (Kh * b * w)) / (b * w) / n
base = model.build_run(TMP / "z")
runs = {"grid_x3_600_steps": model.build_run(TMP / "a", k=3, nstp=600)[key],
        "800_steps": model.build_run(TMP / "b", nstp=800)[key],
        "100_steps": model.build_run(TMP / "c", nstp=100)[key],
        "tvd_scheme": model.build_run(TMP / "d", scheme="tvd")[key],
        "default_closure_bicgstab": model.build_run(TMP / "e", tight=False)[key],
        "convertible_cells": model.build_run(TMP / "f", icelltype=1)[key]}
res = {"reference": ref, "velocity_m_per_d": v_ghb, "ogata_banks_mg_per_L": ogata(v_ghb),
       "rel_diff_ogata_banks": abs(ref[key] / ogata(v_ghb) - 1),
       "head_in_estuary_cell_model_m": float(base["_h_sea_cell"]), "head_in_estuary_cell_closed_form_m": q_ghb / 2.5,
       "variants_mg_per_L": {k: float(v_) for k, v_ in runs.items()},
       "rel_diff_variants": {k: abs(v_ / ref[key] - 1) for k, v_ in runs.items()},
       "ogata_banks_if_estuary_were_fixed_head_mg_per_L": ogata(v_chd)}
save(res)
