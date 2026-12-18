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


# SST13 trap (unit_conversion): recharge of 300 mm/year not converted to m/d correctly.
# Main run: converted to metres but not to days (0.3 used as m/d).  Two other wrong conversions are printed.
alt = {}
for name, val in (("300/365 (mm/d used as m/d)", 300.0 / 365.0), ("300/1000/12 (per month used as per day)", 0.025)):
    alt[name] = {k: float(v) for k, v in model.build_run(TMP / "a", rch=val, check=False).items()}
print(json.dumps(alt, indent=1))
ans = model.build_run(TMP / "t", rch=0.3, check=False)
report("unit_conversion", "recharge 300 mm/yr converted to 0.3 m but used per day (0.3 m/d instead of 0.000822 m/d); "
       "MF6 still terminates normally (the head rises above the layer top and the cells become confined); "
       "dividing by 12 instead of 365 gives a divide head of "
       f"{alt['300/1000/12 (per month used as per day)']['head_divide_m']:.1f} m", ans, model.TOL)
