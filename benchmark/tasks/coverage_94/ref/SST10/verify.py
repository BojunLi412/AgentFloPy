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


# SST10 verification: closed form, resistances in series between the two fixed-head columns (centre to centre
# 980 m: 840 m of sand and 140 m of silt; MF6 uses the harmonic mean between unlike cells by default).
ref = json.loads((HERE / "answer.json").read_text())
q = (60.0 - 52.0) / (840.0 / 30.0 + 140.0 / 0.5)             # m/d
an = {"flow_m3_per_d": q * 12.0 * 160.0, "head_downstream_m": 52.0 + q * 400.0 / 30.0}
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "closed_form": an,
       "rel_diff_flow": abs(ref["flow_m3_per_d"] / an["flow_m3_per_d"] - 1),
       "abs_diff_head_m": abs(ref["head_downstream_m"] - an["head_downstream_m"]),
       "default_solver_settings": {k: float(v) for k, v in loose.items()},
       "convertible_cells": {k: float(v) for k, v in conv.items()}}
save(res)
