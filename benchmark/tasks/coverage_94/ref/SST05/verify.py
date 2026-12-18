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


# SST05 verification: closed form for one-dimensional flow with head-proportional evapotranspiration,
# T u'' = (rate/depth) u with u = h - (surface - depth) in the wetland (from 12.5 m to 987.5 m south of the canal
# node), no evapotranspiration in the first 12.5 m, no flow at the southern edge; and the water balance
# (canal inflow = evapotranspiration).
ref = json.loads((HERE / "answer.json").read_text())
T, rate, depth, surf, hc, W = 2.0 * 100.0, 0.004, 2.0, 10.0, 9.5, 250.0
lam = np.sqrt(T * depth / rate)
Lw, gap = 975.0, 12.5
uc = hc - (surf - depth)
A = uc / (np.cosh(Lw / lam) + gap / lam * np.sinh(Lw / lam))
an = {"head_south_m": float(surf - depth + A * np.cosh(gap / lam)),          # centre of row 40
      "et_flow_m3_per_d": float(T * W * A * np.sinh(Lw / lam) / lam)}
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
noet = model.build_run(TMP / "noet", evt=False)
res = {"reference": ref, "closed_form": an,
       "abs_diff_head_closed_form_m": abs(ref["head_south_m"] - an["head_south_m"]),
       "rel_diff_et_closed_form": abs(ref["et_flow_m3_per_d"] / an["et_flow_m3_per_d"] - 1),
       "default_solver": {k: float(v) for k, v in loose.items()},
       "convertible_cells": {k: float(v) for k, v in conv.items()},
       "without_evapotranspiration": {k: float(v) for k, v in noet.items()}}

# ---- added after the second review: solver presets ---------------------------------------------------------------
# The request states a starting head of 9.5 m and an outer and inner head-change closure of 1e-6 m.  Check that
# every built-in IMS preset then gives the key, and keep examples of what a preset alone can do (MODERATE, closure 0.01 m, from 25 m).
def over_tol(r):
    return max(abs(r[k] - ref[k]) / (abs(ref[k]) * model.TOL[k][1] if model.TOL[k][0] == "rel" else model.TOL[k][1])
               for k in ref)


stated = {}
for preset in (None, "SIMPLE", "MODERATE", "COMPLEX"):
    opts = {"outer_dvclose": 1e-6, "inner_dvclose": 1e-6}
    if preset:
        opts["complexity"] = preset
    stated[preset or "MF6_DEFAULT"] = over_tol(model.build_run(TMP / "p", ims=opts, check=False))
preset_alone = {}
for preset, s0 in (("MODERATE", 25.0), ("MODERATE", 10.0), ("COMPLEX", 25.0)):
    name = f"{preset}_only_start_{s0:g}_m"
    try:
        r = model.build_run(TMP / "q", strt=s0, ims={"complexity": preset}, check=False)
        preset_alone[name] = dict({k: float(r[k]) for k in ref}, difference_over_tolerance=over_tol(r))
    except RuntimeError:
        preset_alone[name] = "MF6 did not converge"
res["stated_start_and_closure_1e-6_difference_over_tolerance"] = stated
res["preset_without_stated_closure"] = preset_alone
save(res)
