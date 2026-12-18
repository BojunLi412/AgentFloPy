"""XCA06 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_mf6_behavior_drawdown_obs", "mf6_behavior", ["drawdown_obs"],
     "The delivered OBS file asks for DRAWDOWN; MF6 writes IC strt (100 m) minus head, not the change since the pre-test steady state."),
    ("2_mf6_behavior_ts_method", "mf6_behavior", ["ts_linear"],
     "Measured rate steps written into the delivered time-series file with its METHOD LINEAR: MF6 ramps the rate between entries (step-averaged) instead of holding it."),
    ("3_time_discretization_offset", "time_discretization", ["ts_no_offset"],
     "Pumping record (hours since pump start) put into the time series without the 1-day steady period that precedes the test in model time."),
    ("4_unit_conversion", "unit_conversion", ["rate_no_conversion"],
     "Pumping rates entered in L/s (not x 86.4 to m3/d) in the time series."),
    ("5_cell_vs_wellbore", "cell_vs_wellbore", ["cell_head_for_well"],
     "Drawdown measured in the pumped well compared with the head of the cell that holds PW-1 instead of the MAW well head."),
    ("6_output_extraction_depletion", "output_extraction", ["sfr_raw_sign"],
     "Gain between the gauges computed from the SFR DOWNSTREAM-FLOW values as written (negative), so the depletion gets the wrong sign."),
    ("7_objective_definition", "objective_definition", ["unweighted"],
     "Unweighted sum of squares (drawdowns in m, depletion in L/s) instead of dividing by 0.01 m, 0.05 m and 2 L/s."),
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
