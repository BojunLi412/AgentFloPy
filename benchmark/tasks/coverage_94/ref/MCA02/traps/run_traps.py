"""MCA02 trap runs: full recalibration with each wrong setting; shift of every key relative to its tolerance.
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
    ("1_mf6_behavior_source_persists", "mf6_behavior", "src_persists",
     "Mass source listed for stress period 1 only: MF6 keeps the last PERIOD block active, so 2500 g/d continues for the whole run."),
    ("2_objective_definition_nondetects", "objective_definition", "nondetects_used",
     "Non-detect rows (nd = 1, field holds the reporting limit 0.5 mg/L) used as measured concentrations."),
    ("3_unit_conversion_mass", "unit_conversion", "mass_kg",
     "Source rate entered as 2.5 (kg/d) while concentrations are read as mg/L (needs 2500 g/d)."),
    ("4_default_values_advection", "default_values", "adv_default",
     "ADV scheme left at the MF6 default (upstream) instead of TVD: numerical dispersion replaces part of alpha_L."),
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
