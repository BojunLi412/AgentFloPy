"""MSU02 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())
REF = json.loads((HERE.parent / "answer.json").read_text())


def record(name, ttype, what, ans, extra=None):
    shift = {k: abs(ans[k] - REF[k]) / (TOL[k][1] * (abs(REF[k]) if TOL[k][0] == "rel" else 1.0)) for k in REF}
    out = {"trap": what, "trap_type": ttype, "answer": ans, "reference": REF, "shift_over_tol": shift,
           "moves_a_key_beyond_tol": max(shift.values()) > 1.0}
    if extra:
        out.update(extra)
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "1b", "2", "3", "x"]
    if "1" in which:
        record("01_unit_conversion_bulk_density", "unit_conversion",
               "bulk density 106 lb/ft3 used directly with Kd in mL/g (rho_b*Kd not dimensionless)",
               m.statistics(m.run_ensemble(rhob=m.RHOB_LB_FT3)))
    if "1b" in which:
        record("01b_unit_conversion_gpm", "unit_conversion",
               "well rate 25 gpm converted with 7.48 gal/ft3 but without the minutes-per-day factor (3.34 ft3/d)",
               m.statistics(m.run_ensemble(q_cfd=25.0 / 7.48052)))
    if "2" in which:
        record("02_mf6_behavior_sorption_keyword", "mf6_behavior",
               "MST given BULK_DENSITY and DISTCOEF but not the SORPTION keyword: MF6 only warns and ignores both",
               m.statistics(m.run_ensemble(sorption=False)))
    if "3" in which:
        record("note_upstream_weighting_not_a_trap", "not listed (moves no key beyond tolerance)",
               "ADV scheme left at the default (upstream) instead of TVD", m.statistics(m.run_ensemble(scheme="UPSTREAM")))
    if "x" in which:   # not a listed trap: statistic of the wrong object (one run at the mean parameter set)
        ens = m.read_ensemble()
        pm = {k: float(np.mean([p[k] for p in ens])) for k in ens[0]}
        c = m.simulate(pm)
        (HERE / "note_run_at_mean_parameters.json").write_text(json.dumps({"c_at_mean_parameters_mgL": c, "ensemble_mean_mgL": REF["c_mean_mgL"]}, indent=1))
        print("run at mean parameters", c, "ensemble mean", REF["c_mean_mgL"])
