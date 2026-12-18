"""XCA09 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_mf6_behavior_auxmultname", "mf6_behavior", ["cond_column_replaced"],
     "The RIV package has AUXMULTNAME leak: MF6 multiplies the conductance column (here the bed area) by the auxiliary column leak. Writing leakance x area into the conductance column while the multiplier keeps its old value 0.05 makes the conductance 20 times too small."),
    ("2_mf6_behavior_obs_digits", "mf6_behavior", ["obs_digits4"],
     "The delivered OBS file has DIGITS 4: simulated heads are written with 4 significant digits (1 cm steps), coarser than the 1 cm data error and too coarse for difference quotients."),
    ("3_storage_setting_storagecoefficient", "storage_setting", ["ss_into_s_array"],
     "The delivered STO has the option STORAGECOEFFICIENT, so the SS array is the storage coefficient S = Ss x 15 m; a specific storage written into it directly is 15 times too small as storage."),
    ("4_unit_conversion", "unit_conversion", ["ditch_no_conversion", "ts_hours_as_days"],
     "The model works in m and days while the record is in cm above a gauge zero and in hours: (a) the ditch discharge comes out in m3/d and has to be divided by 86.4 to give L/s; (b) record times written into the time series in hours without dividing by 24 stretch the flood 24 times (the series still covers the run, so MF6 does not complain). (Omitting the gauge zero is not silent: MF6 stops because the stage is below the river bottom.)"),
    ("5_time_discretization_offset", "time_discretization", ["no_time_offset"],
     "Flood record and readings (hours since the start of the flood) used without the 1-day steady period that precedes the flood in model time."),
    ("6_objective_definition", "objective_definition", ["unweighted"],
     "Unweighted sum of squares instead of residuals divided by 0.01 m (PZ-1, PZ-2) and 0.03 m (PZ-3)."),
    ("7_time_discretization_stage_held", "time_discretization", ["ts_stepwise"],
     "Stage readings held until the next reading (METHOD STEPWISE, or one stage per time step taken at a step edge) instead of varying linearly between readings: every 2-hour step then sees the stage at its start, about one hour late on average."),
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
