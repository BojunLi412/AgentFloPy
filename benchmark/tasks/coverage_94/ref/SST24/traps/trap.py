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


# SST24 trap (storage_setting): the storage package without a STEADY-STATE entry for stress period 1.  In MF6
# 6.8.1 a model with the STO package is transient in every period unless STEADY-STATE is specified, so period 1
# (1 day, started from 25 m everywhere) is not the equilibrium flow field.  Second wrong variant: all steady.
ans = model.build_run(TMP / "t", sto="all_transient")
lst = (TMP / "t" / "gwf.lst").read_text()
flags = [" ".join(l.split()) for l in lst.splitlines() if "STRESS PERIOD" in l and " IS " in l]
print(flags)
ans = {k: v for k, v in ans.items() if not k.startswith("_")}
alt = model.build_run(TMP / "t2", sto="all_steady")
print("all periods steady:", {k: float(v) for k, v in alt.items() if not k.startswith("_")})
report("storage_setting", "STO written with TRANSIENT for period 2 only: period 1 is then transient as well "
       f"(listing: {flags}), so the 'pre-pumping' heads are not at equilibrium; with both periods steady the keys "
       f"become {alt['drawdown_obs_m']:.3f} m and {alt['head_obs_end_m']:.3f} m", ans, model.TOL)
