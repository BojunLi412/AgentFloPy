import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model  # noqa: E402

TMP = HERE / "_tmp"
REF = json.loads((HERE.parent / "answer.json").read_text())


def report(name, description, trap_answer, tol):
    """Shift of every key relative to its tolerance; tol = {key: ("rel"|"abs", value)}."""
    rows = {}
    for k, ref in REF.items():
        kind, t = tol[k]
        allowed = abs(ref) * t if kind == "rel" else t
        shift = trap_answer[k] - ref
        rows[k] = {"reference": ref, "trap": float(trap_answer[k]), "shift": float(shift),
                   "tolerance": float(allowed), "shift_over_tol": float(abs(shift) / allowed)}
    res = {"trap": name, "description": description, "keys": rows,
           "moves_a_key_beyond_tol": bool(max(r["shift_over_tol"] for r in rows.values()) > 1.0)}
    shutil.rmtree(TMP, ignore_errors=True)
    (HERE / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


# SST26 trap (default_values): PRP without EXTEND_TRACKING in a simulation whose only stress period is 1 day long.
# By default MF6 terminates particles at the end of the last time step, so the last track record is at t = 1 d.
ans = model.build_run(TMP / "t", extend=False)
print("last record: x =", ans.pop("_x_end"), " istatus =", ans.pop("_istatus"))
report("default_values", "PRP without EXTEND_TRACKING: the particle is terminated at the end of the 1-day "
       "simulation (istatus 10) after moving 6 cm; the last track time is 1 d, not the travel time", ans, model.TOL)
