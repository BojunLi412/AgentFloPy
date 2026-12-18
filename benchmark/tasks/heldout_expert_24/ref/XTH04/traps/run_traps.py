"""XTH04 trap runs: one model run per listed trap; shift of every key relative to its tolerance.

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
    ("T1_density_solid_bulk", "mf6_behavior", {"density_solid_is_bulk": True},
     "dry bulk density entered as EST DENSITY_SOLID: MF6 multiplies DENSITY_SOLID by (1 - porosity), so it must be the "
     "grain density (in SEAWAT/MT3D heat-as-sorption the bulk density is used)"),
    ("T2_kts_bulk", "mf6_behavior", {"kts_is_bulk": True},
     "bulk (saturated) thermal conductivity entered as CND KTS with KTW = water: MF6 forms "
     "theta*KTW*sat + (1-theta)*KTS, so KTS must be the solid-grain conductivity"),
    ("T3_atv_not_ath2", "mf6_behavior", {"atv_only": True},
     "vertical transverse thermal dispersivity entered as ATV only: for horizontal flow MF6 uses ATH2 (defaults to ATH1)"),
    ("T4_conductivity_W_not_per_day", "unit_conversion", {"conductivity_not_per_day": True},
     "thermal conductivities entered in W/m/K (J/s) in a model whose time unit is days"),
    ("T5_degF_season_uncorrected", "data_issue", {"degF_uncorrected": True},
     "summer-2027 warm-well injection temperatures used as listed (61-63, i.e. degF under a degC header)"),
    ("T6_cell_temp_for_well", "cell_vs_wellbore", {"cell_temp_for_well": True},
     "warm-well extraction temperature taken from the aquifer cell at mid-screen instead of the MAW/MWE well temperature"),
    ("T7_efficiency_vs_0C", "output_extraction", {"efficiency_vs_zero_C": True},
     "recovery efficiency computed from energies relative to 0 degC instead of the ambient 11.5 degC"),
    ("T8_mwe_injection_temp_missing", "default_values", {"mwe_rate_temp_missing": True},
     "MWE RATE (injection) temperatures not set: injected water silently enters the wells at 0 degC"),
]


def one(i):
    if i < 0:
        return "base", M.build_run(HERE / "ws" / "base")
    name, ttype, v, desc = TRAPS[i]
    return name, M.build_run(HERE / "ws" / name, v)


def main():
    with ProcessPoolExecutor(max_workers=9) as ex:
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
