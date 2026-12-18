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


# SST07 verification: no closed form (two leaky sea edges), so grid refinement x3 (same sea footprint and
# conductance per unit area), the water balance, default solver and convertible cells.
ref = json.loads((HERE / "answer.json").read_text())
k3 = model.build_run(TMP / "k3", k=3)
loose = model.build_run(TMP / "loose", tight=False)
conv = model.build_run(TMP / "conv", icelltype=1)
res = {"reference": ref, "refined_x3": {k: float(v) for k, v in k3.items()},
       "max_abs_diff_refined_x3_m": max(abs(ref[k] - k3[k]) for k in ref),
       "max_abs_diff_default_solver_m": max(abs(ref[k] - loose[k]) for k in ref),
       "max_abs_diff_convertible_cells_m": max(abs(ref[k] - conv[k]) for k in ref),
       "recharge_total_m3_per_d": 0.0008 * 1500.0 * 1500.0,
       "mean_head_rise_in_sea_cells_m": 0.0008 * 1500.0 * 1500.0 / (119 * 20.0)}

# ---- added after the second review: solver presets ---------------------------------------------------------------
# The request states a starting head of 1 m and an outer and inner head-change closure of 1e-6 m.  Check that
# every built-in IMS preset then gives the key, and keep examples of what a preset alone can do (COMPLEX, closure 0.1 m, from 17 m).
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
for preset, s0 in (("COMPLEX", 17.0), ("COMPLEX", 1.0), ("MODERATE", 17.0)):
    name = f"{preset}_only_start_{s0:g}_m"
    try:
        r = model.build_run(TMP / "q", strt=s0, ims={"complexity": preset}, check=False)
        preset_alone[name] = dict({k: float(r[k]) for k in ref}, difference_over_tolerance=over_tol(r))
    except RuntimeError:
        preset_alone[name] = "MF6 did not converge"
res["stated_start_and_closure_1e-6_difference_over_tolerance"] = stated
res["preset_without_stated_closure"] = preset_alone
save(res)
