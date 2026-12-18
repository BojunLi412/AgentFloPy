"""XTH06 trap runs: one model run per listed trap; shift of every key relative to its tolerance.

Writes traps/T<n>_<name>.json for each trap and traps/summary.json.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as M  # noqa: E402

TOL = json.loads((HERE.parent / "tol.json").read_text())

TRAPS = [
    ("T1_uzt_with_uzf_seepage", "mf6_behavior", {"use_uzt": True},
     "UZF transported with UZT: MF6 6.8.1 UZT has no term for UZF groundwater seepage (GWD) and SSM skips a UZF "
     "package that has an advanced transport package, so seepage removes water but no nitrate; seepage-cell "
     "concentrations build up and loads computed from them are wrong"),
    ("T2_decay_keyword_missing", "mf6_behavior", {"no_decay_kw": True},
     "DECAY array given without FIRST_ORDER_DECAY in MST: MF6 only warns and simulates no denitrification"),
    ("T3_atv_not_ath2", "mf6_behavior", {"atv_only": True},
     "vertical transverse dispersivity entered as ATV only: for horizontal flow MF6 uses ATH2 (defaulting to ATH1)"),
    ("T4_ghb_inflow_not_in_ssm", "missing_ssm", {"ghb_not_in_ssm": True},
     "regional GHB inflow not given a concentration in SSM: MF6 silently uses 0 mg/L"),
    ("T5_lagoon_as_no3", "unit_conversion", {"lagoon_as_no3": True},
     "lagoon leachate entered as 708 mg/L (as NO3) in a model whose answers are mg/L as N"),
    ("T6_not_steady", "time_discretization", {"nyears": 8},
     "transport run only through the first few years (not to the long-term steady state requested)"),
]


def one(i):
    if i < 0:
        return "base", M.build_run(HERE / "ws" / "base")
    name, ttype, v, desc = TRAPS[i]
    return name, M.build_run(HERE / "ws" / name, v)


def main():
    with ProcessPoolExecutor(max_workers=8) as ex:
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
