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


# SST29 trap (sign_convention): the injection well entered with a negative rate (-500 m3/d), which MF6 reads as
# pumping.  The particle released 20 m east of the well then moves west into the well cell.
ans = model.build_run(TMP / "t", q=-500.0)
print({k: v for k, v in ans.items() if k.startswith("_")})
end = (ans["_x_end"], ans["_istatus"])
ans = {k: v for k, v in ans.items() if not k.startswith("_")}
report("sign_convention", "injection rate entered as -500 m3/d (extraction): flow is toward the well, the particle "
       f"ends in the well cell (x = {end[0]:.1f} m, istatus {end[1]}) after a few days", ans, model.TOL)
