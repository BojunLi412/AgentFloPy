"""HSU04 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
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
    out.update(extra or {})
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


if __name__ == "__main__":
    frac, dd, det = m.run_ensemble(iflowface=False, zloc=1.0)
    record("01_mf6_behavior_iflowface", "mf6_behavior",
           "recharge left as a distributed internal source (no IFLOWFACE) and particles released exactly at the water table: "
           "zero vertical velocity at the release point, the particles slide along the water table and pass over the well",
           m.statistics(frac, dd), {"status_counts_set1": det[0]["status"]})
    frac, dd, det = m.run_ensemble(extend=False, perlen=30 * 365.25)
    record("02_mf6_behavior_end_of_simulation", "mf6_behavior",
           "one 30-year stress period without EXTEND_TRACKING: PRT terminates all particles at the end of the last time step "
           "(istatus 10); slower particles are not counted", m.statistics(frac, dd), {"status_counts_set1": det[0]["status"]})
    frac, dd, det = m.run_ensemble(q_m3d=6.5 * 3.6)
    g = m.geometry()
    dd2 = [m.simulate(p, g, pumping=False, track=False)["h_n2"] - m.simulate(p, g, track=False, q_m3d=6.5 * 3.6)["h_n2"]
           for p in m.read_sets()]
    record("03_unit_conversion_rate", "unit_conversion", "6.5 L/s converted with 3.6 (m3/h) and used as m3/d",
           m.statistics(frac, dd2))
    frac, dd, det = m.run_ensemble()
    f5 = np.array([r["n_status5"] / r["n_released"] for r in det])
    record("04_output_extraction_status_only", "output_extraction",
           "captured particles identified by termination status alone (istatus 5, cell with no exit face) instead of by the "
           "cell of termination: the particles that end in the river cells have the same status", m.statistics(f5, dd))
    sets = m.read_sets()
    pm = {k: float(np.mean([p[k] for p in sets])) for k in sets[0]}
    h0 = m.simulate(pm, g, pumping=False, track=False)["h_n2"]
    dd3 = np.array([h0 - m.simulate(p, g, track=False)["h_n2"] for p in sets])
    record("05_objective_definition_one_reference_run", "objective_definition",
           "drawdown of every set measured against a single no-pumping run (mean parameters) instead of the no-pumping run "
           "of the same parameter set", m.statistics(frac, dd3))
