"""HCA03 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_unit_conversion_gpm", "unit_conversion", "gal_per_day",
     "Pumping rate converted as gpm x 1440 (gallons per day) and used as ft3/d, i.e. without 7.48 gal/ft3, in test and prediction."),
    ("2_storage_setting_storativity", "storage_setting", "s_as_ss",
     "Storativity S of the 60 ft aquifer entered directly as specific storage SS (not divided by the thickness)."),
    ("3_mf6_behavior_iconvert", "mf6_behavior", "iconvert_default",
     "STO ICONVERT left at 0 (flopy/MF6 default) for the surficial sand: MF6 then ignores SY and uses SS x thickness only."),
    ("4_time_discretization", "time_discretization", "coarse_steps",
     "48 uniform 1-hour time steps with each reading compared at the nearest step end, instead of one step per reading interval."),
    ("5_objective_definition", "objective_definition", "pooled_sse",
     "Pooled sum of squared residuals of all readings instead of the sum over wells of each well's mean squared residual."),
]


def job(variant):
    return M.solve(variant=variant, tag="t_" + str(variant))


def main(nj):
    with Pool(nj) as pool:
        res = pool.map(job, [None] + [t[2] for t in TRAPS])
    ref = res[0][0]
    for (name, typ, variant, text), (ans, extra) in zip(TRAPS, res[1:]):
        sh = {}
        for k, (kind, tol) in M.TOL.items():
            sh[k] = {"trap": ans[k], "reference": ref[k],
                     "shift_over_tol": round(abs(ans[k] - ref[k]) / (tol * abs(ref[k]) if kind == "rel" else tol), 2)}
        worst = max(v["shift_over_tol"] for v in sh.values())
        rec = {"trap": name, "type": typ, "what": text, "keys": sh, "max_shift_over_tol": worst,
               "moves_a_key_beyond_tol": bool(worst > 1.0)}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        print(name, {k: v["shift_over_tol"] for k, v in sh.items()})
    clean_binaries(HERE.parent / "ws")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
