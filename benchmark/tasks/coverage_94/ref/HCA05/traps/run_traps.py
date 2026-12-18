"""HCA05 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_data_issue_pumping_label", "data_issue", ["pumping_as_labelled"],
     "pumping.csv used as labelled (m3/d); the values are L/s (only that reading reproduces the metered yearly totals)."),
    ("2_mf6_behavior_steady_persists", "mf6_behavior", ["steady_persists"],
     "STO: STEADY-STATE declared for period 1 and no TRANSIENT keyword for period 2: MF6 keeps every later period steady."),
    ("3_storage_setting_iconvert", "storage_setting", ["iconvert_default"],
     "STO ICONVERT left at 0 (the delivered NPF has ICELLTYPE 0): SY is ignored and only SS x thickness acts."),
    ("4_existing_model_setting_ic", "existing_model_setting", ["start_from_delivered_ic"],
     "Transient run started from the delivered IC (a uniform 60 m first guess) instead of the steady state of the delivered model."),
    ("5_unit_conversion_recharge", "unit_conversion", ["mm_per_month_as_mm_per_day"],
     "Monthly recharge depth (mm per month) used as a rate in mm/d (not divided by the days of the month)."),
    ("6_output_extraction_month_ends", "output_extraction", ["rows_misindexed"],
     "The observation file has one row per time step (the steady period first, then 3 per month); month-end heads are rows 4, 7, 10, ... Taking rows 3, 6, 9, ... (steady row not skipped) compares each reading with the head one time step (about 10 days) earlier."),
]


NOT_A_TRAP = ["uniform_months"]   # every month 30 days long: largest shift 0.99 tol, so it is not listed as a trap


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
