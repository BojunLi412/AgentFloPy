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


# SST03 verification: exact solution of the one-dimensional finite-difference problem (the model is uniform
# from west to east) and the water balance of the budget key.
ref = json.loads((HERE / "answer.json").read_text())
T, d, C, stage, N = 15.0 * 20.0, 100.0, 150.0, 25.0, 0.0006
gain = N * 10 * 30 * d * d                      # all recharge leaves through the river
q_col = N * 10 * d * d                          # per column of cells
h = stage + q_col / C                           # head in the river cell (row 20)
for j in range(19, 0, -1):                      # interface between rows j and j+1 carries the recharge of rows 1..min(j,10)
    h += N * d * d * min(j, 10) / T
an = {"river_gain_m3_per_d": gain, "head_north_m": h}
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "closed_form": an,
       "rel_diff_river_gain": abs(ref["river_gain_m3_per_d"] / gain - 1),
       "abs_diff_head_m": abs(ref["head_north_m"] - h),
       "default_solver_settings": {k: float(v) for k, v in loose.items()},
       "convertible_cells": {k: float(v) for k, v in conv.items()}}

# ---- added after the second review: solver presets ---------------------------------------------------------------
# The request states a starting head of 26 m and an outer and inner head-change closure of 1e-6 m.  Check that
# every built-in IMS preset then gives the key, and keep examples of what a preset alone can do (COMPLEX, closure 0.1 m, from 1 m and 2 m).
def over_tol(r):
    return max(abs(r[k] - ref[k]) / (abs(ref[k]) * model.TOL[k][1] if model.TOL[k][0] == "rel" else model.TOL[k][1])
               for k in ref)


stated = {}
for preset in (None, "SIMPLE", "MODERATE", "COMPLEX"):
    opts = {"outer_dvclose": 1e-6, "inner_dvclose": 1e-6}
    if preset:
        opts["complexity"] = preset
    stated[preset or "MF6_DEFAULT"] = over_tol(model.build_run(TMP / "p", ims=opts))
preset_alone = {}
for preset, s0 in (("COMPLEX", 1.0), ("COMPLEX", 2.0), ("MODERATE", 2.0)):
    name = f"{preset}_only_start_{s0:g}_m"
    try:
        r = model.build_run(TMP / "q", strt=s0, ims={"complexity": preset})
        preset_alone[name] = dict({k: float(r[k]) for k in ref}, difference_over_tolerance=over_tol(r))
    except RuntimeError:
        preset_alone[name] = "MF6 did not converge"
res["stated_start_and_closure_1e-6_difference_over_tolerance"] = stated
res["preset_without_stated_closure"] = preset_alone
save(res)
