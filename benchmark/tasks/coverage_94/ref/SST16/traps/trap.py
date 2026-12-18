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


# SST16 trap (unit_conversion): maximum evapotranspiration rate of 6 mm/d entered as 6 (m/d).
ans = model.build_run(TMP / "t", et=6.0)
ans = {k: v for k, v in ans.items() if not k.startswith("_")}
alt = model.build_run(TMP / "t2", et=0.6)
print("0.6 (cm/d read as m/d):", {k: float(v) for k, v in alt.items()})
report("unit_conversion", "maximum evapotranspiration rate 6 mm/d entered as 6 m/d (not divided by 1000): the "
       "water table in the grove is pulled down to the extinction elevation", ans, model.TOL)
