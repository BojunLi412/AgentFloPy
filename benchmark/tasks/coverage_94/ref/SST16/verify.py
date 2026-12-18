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


# SST16 verification: no closed form (square grove, rectangular ring, unconfined, head-dependent ET), so grid
# refinement x3 and x5, the water balance (ditch inflow = evapotranspiration), the Newton formulation, default
# solver settings from several starting heads, and the answer a confined layer would give.
ref = json.loads((HERE / "answer.json").read_text())
base = model.build_run(TMP / "b")
runs = {"grid_x3": model.build_run(TMP / "k3", k=3), "grid_x5": model.build_run(TMP / "k5", k=5),
        "newton": model.build_run(TMP / "nw", newton=True)}
for s0 in (1.0, 6.5, 9.0, 10.0):
    runs[f"default_solver_start_{s0:g}"] = model.build_run(TMP / "loose", tight=False, strt=s0)
conf = model.build_run(TMP / "conf", icelltype=0)
res = {"reference": ref, "grove_head_range_m": [float(base["_grove_min"]), float(base["_grove_max"])],
       "et_surface_and_extinction_elevation_m": [10.0, 6.0],
       "variants": {n: {k: float(r[k]) for k in ref} for n, r in runs.items()},
       "rel_diff_et": {n: abs(r["et_flow_m3_per_d"] / ref["et_flow_m3_per_d"] - 1) for n, r in runs.items()},
       "abs_diff_head_m": {n: abs(r["head_grove_m"] - ref["head_grove_m"]) for n, r in runs.items()},
       "confined_instead_of_unconfined": {k: float(conf[k]) for k in ref}}

# ---- added after the second review: the solver sentence of the request ----------------------------------------
# The request states the starting head and "both the outer and the inner head-change closure of the solver 1e-6 m".
# Check that every built-in IMS preset then gives the key, and record what happens when only the outer criterion
# is tightened (the reading that the earlier, shorter wording allowed).
def over_tol(r):
    return max(abs(r[k] - ref[k]) / (abs(ref[k]) * model.TOL[k][1] if model.TOL[k][0] == "rel" else model.TOL[k][1])
               for k in ref)


stated, outer_only = {}, {}
for preset in (None, "SIMPLE", "MODERATE", "COMPLEX"):
    name = preset or "MF6_DEFAULT"
    opts = {"complexity": preset} if preset else {}
    stated[name] = over_tol(model.build_run(TMP / "p", ims=dict(opts, outer_dvclose=1e-6, inner_dvclose=1e-6)))
    try:
        outer_only[name] = over_tol(model.build_run(TMP / "q", ims=dict(opts, outer_dvclose=1e-6)))
    except RuntimeError:
        outer_only[name] = "MF6 did not converge"
res["stated_start_and_closure_1e-6_difference_over_tolerance"] = stated
res["outer_closure_1e-6_only"] = outer_only
save(res)
