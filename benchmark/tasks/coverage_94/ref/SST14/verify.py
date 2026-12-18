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


# SST14 verification: no closed form (rectangular drain field, square boundary, unconfined), so grid refinement
# x3 and x5 with the same drain footprint and conductance per unit area, the Newton formulation, the default
# solver settings from several starting heads, and a Dupuit-Thiem order-of-magnitude estimate.
ref = json.loads((HERE / "answer.json").read_text())
key = "pit_inflow_L_per_s"
k3 = model.build_run(TMP / "k3", k=3)
k5 = model.build_run(TMP / "k5", k=5)
newt = model.build_run(TMP / "nw", newton=True)
loose = max(abs(model.build_run(TMP / "loose", tight=False, strt=s0)[key] / ref[key] - 1) for s0 in (13.0, 18.0, 20.0))
conf = model.build_run(TMP / "conf", icelltype=0)
res = {"reference": ref, "refined_x3": float(k3[key]), "refined_x5": float(k5[key]),
       "rel_diff_refined_x3": abs(k3[key] / ref[key] - 1), "rel_diff_refined_x5": abs(k5[key] / ref[key] - 1),
       "rel_diff_newton": abs(newt[key] / ref[key] - 1), "max_rel_diff_default_solver_any_start": loose,
       "confined_instead_of_unconfined_L_per_s": float(conf[key])}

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
