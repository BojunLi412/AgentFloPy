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


# SST23 trap (storage_setting): the storage package left with confined cells in every layer (ICONVERT = 0, the
# flopy default).  The specific yield of the water-table layer is then not used; the closed system has only
# Ss x thickness to give water and the heads fall by metres.
ans = model.build_run(TMP / "t", iconvert=(0, 0, 0))
wt = ans["_dd_water_table_mean"]
ans = {k: v for k, v in ans.items() if not k.startswith("_")}
report("storage_setting", "STO with iconvert = 0 in all layers: the specific yield 0.1 of layer 1 is ignored "
       f"(storage Ss x thickness = 1.5e-4), the mean water-table drawdown becomes {wt:.2f} m instead of 0.02 m", ans, model.TOL)
