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


# SST22 trap (default_values): bulk density and distribution coefficient are given to MST but the SORPTION
# keyword is not set.  MF6 then runs without sorption and only prints a warning in the listing file.
ans = model.build_run(TMP / "t", sorption=False)
lst = (TMP / "t" / "gwt.lst").read_text()
warn = [" ".join(l.split()) for l in lst.splitlines() if "WARNING" in l]
print("\n".join(warn))
report("default_values", "MST given bulk_density and distcoef but not the SORPTION keyword: sorption stays off "
       "(MF6 default), retardation factor 1 instead of 2; listing warnings: " + " | ".join(warn), ans, model.TOL)
