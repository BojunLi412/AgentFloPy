"""XCA08 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_mf6_behavior_rcha_inactive_top", "mf6_behavior", ["rcha_layer1"],
     "Array recharge (RCHA) without IRCH is applied to layer 1; where the layer-1 cell is inactive (the whole sandstone outcrop) MF6 discards it without a message."),
    ("2_mf6_behavior_xt3d", "mf6_behavior", ["no_xt3d"],
     "K tensor rotated by ANGLE1 without the XT3D option: MF6 runs but only uses the directional K along each connection (no cross terms)."),
    ("3_sign_convention_angle", "sign_convention", ["angle_as_azimuth"],
     "Strike N60E (clockwise from north) entered directly as ANGLE1 = 60; MF6 measures ANGLE1 counter-clockwise from the x axis (east), so it is 30."),
    ("4_default_values_k33", "default_values", ["k33_default"],
     "K33 not given: MF6 then uses K33 = K (vertical K equal to horizontal K) instead of 0.2 and 0.05 m/d."),
    ("5_unit_conversion", "unit_conversion", ["rates_no_conversion"],
     "Well rates in L/s entered as m3/d (no factor 86.4), in calibration and prediction."),
    ("6_objective_definition", "objective_definition", ["unweighted"],
     "Unweighted sum of squares (heads in m, spring flow in L/s) instead of dividing by 0.20 m, 0.10 m and 2 L/s."),
    ("7_output_extraction_springs", "output_extraction", ["drn_raw_sign"],
     "Spring discharge taken from the DRN flows with their MF6 sign (negative = out of the aquifer) and compared with the positive gauged discharge."),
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
                if ref[k] is None:           # the infeasible key: a trap run that returns a number is wrong
                    sh[k] = {"trap": ans[k], "reference": None, "shift_over_tol": 0.0 if ans[k] is None else 99.0}
                    continue
                if ans[k] is None:           # the trap turns a numeric key into "infeasible"
                    sh[k] = {"trap": None, "reference": ref[k], "shift_over_tol": 99.0}
                    continue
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
