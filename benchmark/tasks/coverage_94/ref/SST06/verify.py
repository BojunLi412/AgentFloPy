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


# SST06 verification: closed form, vertical resistances in series between the centres of layers 1 and 3.
ref = json.loads((HERE / "answer.json").read_text())
r1, r2a, r2b, r3 = 2.0 / 0.5, 1.0 / 0.002, 1.0 / 0.002, 5.0 / 20.0     # half layers 1 and 3, two halves of the clay
q = (32.0 - 25.0) / (r1 + r2a + r2b + r3)                              # m/d
an = {"leakage_m3_per_d": q * 200.0 * 200.0, "head_clay_m": 32.0 - q * (r1 + r2a)}
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "closed_form": an,
       "rel_diff_leakage": abs(ref["leakage_m3_per_d"] / an["leakage_m3_per_d"] - 1),
       "abs_diff_head_m": abs(ref["head_clay_m"] - an["head_clay_m"]),
       "default_solver_settings": {k: float(v) for k, v in loose.items()},
       "convertible_cells": {k: float(v) for k, v in conv.items()}}
save(res)
