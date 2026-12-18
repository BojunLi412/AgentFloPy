"""XTH01 trap runs: one model run per listed trap; shift of every key relative to its tolerance.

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
    ("T1_porosity_per_aquifer_volume", "mf6_behavior", {"per_aquifer_porosity": True},
     "tracer-test porosities (per aquifer volume, MT3DMS PRSITY/PRSITY2 convention) typed into MST/IST; MF6 defines "
     "MST porosity per mobile-domain volume and IST porosity per immobile-domain volume and multiplies by (1-VOLFRAC) "
     "and VOLFRAC; aquifer dry bulk density used in both domains"),
    ("T2_cim_default_zero", "mf6_behavior", {"cim_default": True},
     "IST CIM not given: MF6 starts the immobile domain at 0 regardless of the IC package (lenses then absorb TCE)"),
    ("T3_sorption_keyword_missing", "mf6_behavior", {"no_sorption_kw": True},
     "BULK_DENSITY and DISTCOEF given but no SORPTION keyword (MST and IST): MF6 only warns and runs without sorption"),
    ("T4_bulk_density_per_aquifer", "mf6_behavior", {"rb_aquifer_both": True},
     "porosities converted correctly but the aquifer dry bulk density (1-0.33)*2.65 used in MST and IST; MF6 bulk "
     "densities are per domain volume, (1-n_domain)*rho_s"),
    ("T5_unweighted_influent", "output_extraction", {"arith_mean": True},
     "plant influent as the arithmetic mean of EW-1 and EW-2 cell concentrations instead of flow-weighted"),
    ("T6_mass_mobile_only", "output_extraction", {"mass_mobile_dissolved_only": True},
     "TCE remaining counted as mobile dissolved mass only (immobile domain and sorbed mass omitted)"),
    ("T7_mass_units", "unit_conversion", {"mass_as_ug": True},
     "concentration (ug/L) x volume (m3) taken as ug instead of mg when converting to kg"),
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
