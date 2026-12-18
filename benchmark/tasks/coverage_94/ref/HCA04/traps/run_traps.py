"""HCA04 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
python run_traps.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

TRAPS = [
    ("1_mf6_behavior_sfr_obs_sign", "mf6_behavior", ["sfr_sign"],
     "SFR DOWNSTREAM-FLOW observations used with the sign MF6 writes (negative = leaving the reach) against positive gauged flows."),
    ("2_unit_conversion", "unit_conversion", ["inflow_no_conversion", "well_no_conversion"],
     "L/s not converted to m3/d: (a) the measured creek inflow 62 L/s entered as 62 m3/d; (b) the new well entered as 25 m3/d."),
    ("3_objective_definition", "objective_definition", ["unweighted"],
     "Unweighted sum of squares (heads in m, flows in L/s) instead of heads / 0.10 m and flows / 5 % of the measured flow."),
    ("4_existing_model_setting_inflow", "existing_model_setting", ["inflow_mean"],
     "Creek inflow left at the delivered mean-flow value (180 L/s) instead of the 62 L/s gauged at S1 on the seepage-run day."),
    ("5_solver_convergence", "solver_convergence", ["loose_ims"],
     "Delivered IMS settings kept (OUTER_DVCLOSE 0.02 m, INNER_DVCLOSE 0.01 m, RCLOSE 50 m3/d): Normal termination but flows not converged."),
]


def job(variant):
    try:
        return M.solve(variant=variant, tag="t_" + str(variant))
    except Exception as e:      # a trap run that does not finish is recorded as such (then it is not silent)
        return ({"error": repr(e)[:300]}, {})


def main(nj):
    variants = [None] + [v for t in TRAPS for v in t[2]]
    with Pool(nj) as pool:
        res = dict(zip(variants, pool.map(job, variants)))
    ref = res[None][0]
    for name, typ, vs, text in TRAPS:
        rec = {"trap": name, "type": typ, "what": text, "runs": {}}
        worst_all = []
        for v in vs:
            ans = res[v][0]
            if "error" in ans:
                rec["runs"][v] = ans
                continue
            sh = {}
            for k, (kind, tol) in M.TOL.items():
                sh[k] = {"trap": ans[k], "reference": ref[k],
                         "shift_over_tol": round(abs(ans[k] - ref[k]) / (tol * abs(ref[k]) if kind == "rel" else tol), 2)}
            worst = max(x["shift_over_tol"] for x in sh.values())
            worst_all.append(worst)
            rec["runs"][v] = {"keys": sh, "max_shift_over_tol": worst}
            print(name, v, {k: x["shift_over_tol"] for k, x in sh.items()})
        rec["moves_a_key_beyond_tol"] = bool(worst_all and min(worst_all) > 1.0)
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
    clean_binaries(HERE.parent / "ws")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
