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


# SST21 trap (storage_setting): the storativity 1.2e-3 entered as specific storage (Ss = 1.2e-3 1/m), i.e. not
# divided by the aquifer thickness and without the STORAGECOEFFICIENT option.
ans = model.build_run(TMP / "t", ss=model.STORATIVITY)
ans.pop("_hmin")
alt = model.build_run(TMP / "t2", transient=False)
print("no TRANSIENT keyword in STO (all periods steady):", {k: float(v) for k, v in alt.items()})
report("storage_setting", "storativity S = 1.2e-3 entered as specific storage (not divided by the 20 m thickness, "
       "no STORAGECOEFFICIENT option), so the storage is 20 times too large", ans, model.TOL)
