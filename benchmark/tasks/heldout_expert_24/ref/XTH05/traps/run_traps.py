"""XTH05 trap runs (each trap re-runs the with-basin / no-basin pair); shift of every key relative to its tol."""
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
    ("T1_sfe_latent_heat_default", "mf6_behavior", {"latent_heat_default": True},
     "stream evaporation kept in SFR but EST LATENT_HEAT_VAPORIZATION left at its default: SFE removes "
     "rho_w*L*Q_evap from every reach (the SFE EVAPORATION temperature is ignored), cooling the creek although the "
     "request excludes surface heat exchange"),
    ("T2_ft_model_density_water_default", "mf6_behavior", {"ft_density_water_default": True},
     "model built in feet but EST DENSITY_WATER left at its default 1000 (meant as kg/m3): in a feet model that is "
     "1000 kg/ft3, i.e. 35x too much water heat capacity in storage and advection"),
    ("T3_sfr_unit_conversion_default", "mf6_behavior", {"sfr_conversion_default": True},
     "SFR LENGTH_CONVERSION/TIME_CONVERSION not set in a feet/day model: MF6 does not derive them from LENGTH_UNITS "
     "or TIME_UNITS and evaluates Manning's equation in m and s (absurd stream stages, wrong exchange)"),
    ("T4_density_solid_bulk", "mf6_behavior", {"density_solid_bulk": True},
     "dry bulk density entered as EST DENSITY_SOLID; MF6 multiplies DENSITY_SOLID by (1 - porosity), so it must be "
     "the grain density"),
    ("T5_atv_not_ath2", "mf6_behavior", {"atv_only": True},
     "vertical transverse thermal dispersivity entered as ATV only: for horizontal flow MF6 uses ATH2 (defaults to ATH1)"),
    ("T6_sfe_inflow_temp_missing", "default_values", {"sfe_inflow_temp_missing": True},
     "SFE INFLOW temperature not set for reach 1: the upstream creek water silently enters at 0 deg"),
    ("T7_gw_temp_unconverted", "unit_conversion", {"gw_temp_unconverted": True},
     "regional groundwater and recharge temperature 52 degF entered as 52 in a degC model"),
    ("T8_baseline_keeps_water", "boundary_type", {"baseline_ambient_water": True},
     "baseline run keeps the basin discharge but at ambient temperature instead of removing the discharge"),
]


def one(i):
    if i < 0:
        return "base", M.run_pair(HERE / "ws" / "base")
    name, ttype, v, desc = TRAPS[i]
    return name, M.run_pair(HERE / "ws" / name, v)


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
        print(name, ttype, beyond, {k: round(shifts[k]["shift_over_tol"], 2) for k in M.KEYS},
              {k: round(r[k], 3) for k in M.KEYS}, flush=True)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
