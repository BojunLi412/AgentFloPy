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


# SST12 trap (unit_conversion): K = 2e-4 m/s used without the full conversion to m/d.
ans = model.build_run(TMP / "t", kh=2.0e-4 * 3600.0)
ans.pop("_hmin")
alt = model.build_run(TMP / "t2", kh=2.0e-4)
alt.pop("_hmin")
print("K entered as 2e-4 m/d:", {k: float(v) for k, v in alt.items()})
report("unit_conversion", "K = 2e-4 m/s converted with 3600 s (m/h) instead of 86400 s/d; entering 2e-4 "
       f"directly as m/d gives river gain {alt['river_gain_m3_per_d']:.1f} m3/d and head {alt['head_obs_m']:.1f} m",
       ans, model.TOL)
