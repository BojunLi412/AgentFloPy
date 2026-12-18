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


# SST30 trap (boundary_type): the perched canal entered as a general-head boundary (stage 16 m, conductance
# 4 m2/d).  A GHB has no bed-bottom limit, so the leakage becomes C (16 - h) instead of the constant C (16 - 15).
ans = model.build_run(TMP / "t", canal="ghb")
ans = {k: v for k, v in ans.items() if not k.startswith("_")}
report("boundary_type", "canal as GHB (or as a river whose bed bottom is not above the water table): leakage "
       "C (stage - head) instead of C (stage - bed bottom), almost twice the flow", ans, model.TOL)
