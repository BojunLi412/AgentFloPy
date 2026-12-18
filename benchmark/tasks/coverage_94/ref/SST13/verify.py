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


# SST13 verification: Dupuit closed form h^2 = hs^2 + (N/K)(L^2 - x^2), x from the divide, L = 592.5 m to the
# centre of the stream column; water balance of the stream gain (MF6 applies no recharge to the fixed-head
# cells, so the gain is the recharge on columns 1-39); grid refinement x3; Newton formulation; default solver.
ref = json.loads((HERE / "answer.json").read_text())
N, K, L, hs = model.RCH_MD, 6.0, 592.5, 10.0
dup = lambda x: float(np.sqrt(hs**2 + N / K * (L**2 - x**2)))
an = {"head_divide_m": dup(7.5), "head_mid_m": dup(292.5), "stream_gain_m3_per_d": N * 39 * 15.0 * 75.0}
k3 = model.build_run(TMP / "k3", k=3)
newt = model.build_run(TMP / "nw", newton=True)
loose = {}
for s0 in (1.0, 10.0, 12.0, 20.0):                 # default solver settings from several starting heads
    r = model.build_run(TMP / "loose", tight=False, strt=s0)
    for kk in ref:
        loose[kk] = max(loose.get(kk, 0.0), abs(ref[kk] - r[kk]))
conf = model.build_run(TMP / "conf", icelltype=0)   # the layer wrongly kept at constant thickness
res = {"reference": ref, "dupuit_closed_form": an,
       "abs_diff_closed_form": {k: abs(ref[k] - an[k]) for k in ref},
       "stream_gain_if_recharge_on_all_40_columns_counted": N * 600.0 * 75.0,
       "refined_x3": {k: float(v) for k, v in k3.items()},
       "abs_diff_refined_x3": {k: abs(ref[k] - k3[k]) for k in ref},
       "abs_diff_newton": {k: abs(ref[k] - newt[k]) for k in ref},
       "max_abs_diff_default_solver_any_start": loose,
       "confined_instead_of_unconfined": {k: float(v) for k, v in conf.items()}}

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
