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


# SST18 verification: Dupuit closed form.  For steady unconfined flow K (H^2 - h^2) / 2 satisfies the same
# equation as T s in a confined aquifer, so h = sqrt(H^2 - 2 Q G / K) with G the exact series (Green's function)
# for a point well in a square with fixed head on all sides (side 1200 m between the centre lines of the ring).
# Also grid refinement x3, the Newton formulation, default solver from several starting heads, and the answer a
# confined layer would give.
ref = json.loads((HERE / "answer.json").read_text())
Q, K, H, a = model.Q_M3D, 8.0, 20.0, 1200.0


def green(x, y, x0=600.0, y0=600.0, nterm=4000):
    n = np.arange(1, nterm + 1)
    kk = n * np.pi / a
    xl, xg = min(x, x0), max(x, x0)
    g = (np.exp(-kk * (xg - xl)) * (1 - np.exp(-2 * kk * xl)) * (1 - np.exp(-2 * kk * (a - xg)))
         / (2 * kk * (1 - np.exp(-2 * kk * a))))
    return float(np.sum(2 / a * np.sin(kk * y0) * np.sin(kk * y) * g))


dd = lambda x, y: H - np.sqrt(H**2 - 2 * Q * green(x, y) / K)
an = {"drawdown_east_m": float(dd(760.0, 600.0)), "drawdown_north_m": float(dd(840.0, 600.0))}   # by symmetry
rel = lambda r: max(abs(r[k] / ref[k] - 1) for k in ref)
k3 = model.build_run(TMP / "k3", k=3)
newt = model.build_run(TMP / "nw", newton=True)
loose = max(rel(model.build_run(TMP / "loose", tight=False, strt=s0)) for s0 in (10.0, 20.0, 25.0))
conf = model.build_run(TMP / "conf", icelltype=0)
res = {"reference": ref, "dupuit_series": an, "max_rel_diff_dupuit_series": rel(an),
       "refined_x3": {k: float(v) for k, v in k3.items() if k in ref}, "max_rel_diff_refined_x3": rel(k3),
       "max_rel_diff_newton": rel(newt), "max_rel_diff_default_solver_any_start": loose,
       "confined_instead_of_unconfined": {k: float(v) for k, v in conf.items() if k in ref},
       "lowest_head_m": float(model.build_run(TMP / "b")["_hmin"])}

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
