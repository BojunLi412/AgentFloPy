"""XTH03 trap runs: one model run per listed trap; shift of every key relative to its tolerance.

Writes traps/T<n>_<name>.json for each trap and traps/summary.json.
"""
from __future__ import annotations

import json
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())

TRAPS = [
    ("T1_atv_not_ath2", "mf6_behavior", {"atv_only": True},
     "vertical transverse dispersivity entered as ATV only: for horizontal flow MF6 uses ATH2 (then equal to ATH1 = "
     "0.8 m) for spreading in z"),
    ("T2_decay_keyword_missing", "mf6_behavior", {"no_decay_kw": True},
     "DECAY/DECAY_SORBED given without FIRST_ORDER_DECAY: MF6 only warns; species do not degrade while the user's "
     "coupling still produces daughters"),
    ("T3_sorption_keyword_missing", "mf6_behavior", {"no_sorption_kw": True},
     "BULK_DENSITY/DISTCOEF given without SORPTION: MF6 only warns and runs without retardation"),
    ("T4_no_molar_yield", "unit_conversion", {"no_yield": True},
     "daughter production with a mass yield of 1 instead of the daughter/parent molar-mass ratio"),
    ("T5_dissolved_only_production", "exchange_setup", {"dissolved_only_production": True},
     "daughter production from the dissolved parent only although decay acts on dissolved + sorbed parent mass"),
    ("T6_single_cell_for_pw4", "cell_vs_wellbore", {"pw4_screen_mid_cell": True},
     "PW-4 concentration read from the aquifer cell at mid-screen instead of the flow-weighted MAW/MWT value"),
    ("T7_lagged_coupling", "api_timing", {"lagged_coupling": True},
     "daughter production set from the parent concentration of the previous time step (before the parent solve)"),
]


PY = sys.executable
RUN_ONE = str(HERE.parent / "run_one.py")


def one(i):
    if i < 0:
        name, v = "base", {}
    else:
        name, _, v, _ = TRAPS[i]
    out = HERE / "ws" / f"{name}.result.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        subprocess.run([PY, RUN_ONE, str(HERE / "ws" / name), json.dumps(v), str(out)], check=False)
    return name, json.loads(out.read_text())


def main():
    with ThreadPoolExecutor(max_workers=8) as ex:
        res = dict(ex.map(one, range(-1, len(TRAPS))))
    base = res["base"]
    summary = {"base": {k: base[k] for k in M.KEYS}, "tol": TOL, "traps": {}}
    for name, ttype, v, desc in TRAPS:
        r = res[name]
        shifts = {}
        for k in M.KEYS:
            kind, t = TOL[k]
            dv = r[k] - base[k]
            shifts[k] = {"value": r[k], "shift": dv,
                         "shift_over_tol": (abs(dv) / abs(base[k]) / t) if kind == "rel" else abs(dv) / t}
        beyond = [k for k in M.KEYS if shifts[k]["shift_over_tol"] > 1.0]
        rec = {"trap": name, "trap_type": ttype, "description": desc, "variant": v, "keys": shifts,
               "keys_beyond_tol": beyond, "normal_termination": True}
        (HERE / f"{name}.json").write_text(json.dumps(rec, indent=1))
        summary["traps"][name] = {"type": ttype, "beyond": beyond,
                                  "max_shift_over_tol": max(s["shift_over_tol"] for s in shifts.values())}
        print(name, ttype, beyond, {k: round(shifts[k]["shift_over_tol"], 2) for k in M.KEYS}, flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
