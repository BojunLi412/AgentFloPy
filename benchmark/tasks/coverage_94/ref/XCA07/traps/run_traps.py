"""XCA07 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_mf6_behavior_decay_keyword", "mf6_behavior", ["no_decay_keyword"],
     "DECAY array written to MST without the FIRST_ORDER_DECAY option: MF6 only prints a warning in the listing and simulates no decay."),
    ("2_default_values_decay_sorbed", "default_values", ["decay_sorbed_zero"],
     "The sorbed phase has its own rate DECAY_SORBED (MF6 stops if it is missing when sorption and decay are active, so this is not silent MF6 behaviour); filled with 0, or left at a start value while DECAY is fitted, only the dissolved benzene degrades."),
    ("3_data_issue_repeated_round", "data_issue", ["duplicates_kept"],
     "The sampling round of 2021-05-18 is listed twice; kept, its residuals count twice."),
    ("4_unit_conversion", "unit_conversion", ["bulk_density_kg_m3", "no_ln2"],
     "(a) bulk density entered as 1700 kg/m3 together with Kd in L/kg (retardation 1000 times too strong); (b) rate = 1 / half-life instead of ln 2 / half-life."),
    ("5_objective_definition", "objective_definition", ["linear_residuals"],
     "Residuals of the concentrations instead of residuals of log10 concentration."),
    ("6_output_extraction_mass_discharge", "output_extraction", ["line_off_by_one"],
     "Mass discharge across the property line read at the faces with zero-based column indices 70 and 71, i.e. one column too far east (the calibration is not affected)."),
    ("7_boundary_type_source_removal", "boundary_type", ["source_zero_conc"],
     "Source removal represented by keeping the constant-concentration cells and setting them to zero (a mass sink) instead of ending the boundary."),
    ("8_mf6_behavior_source_persists", "mf6_behavior", ["source_persists"],
     "No PERIOD block for the constant-concentration package in the last stress period: MF6 keeps the list of period 1 active, so the source is never removed (Normal termination, no message). Prediction step only; the calibration is not affected."),
]


NOT_A_TRAP = ["advective_only"]   # water flow x upstream concentration: 0.77 tol low, inside the tolerance (see verification.json)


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
