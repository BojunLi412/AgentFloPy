"""HHD02 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
import numpy as np
CASES = {
    "reference": {},
    "verify_spinup1000yr": dict(years_spin=1000.0),
    "verify_dt_pump5d_spin45d": dict(dt_pump=5.0, dt_spin=45.0),
    "trap4_density_slope_tds_with_chloride": dict(drhodc=(m.RHO_SEA - m.RHO_F) / m.TDS_SEA),
    "trap5_no_predevelopment_spinup": dict(spinup=False),
}
name = sys.argv[1]
r = m.build(os.path.join(m.WSROOT, name), **CASES[name])
s = m.summarize(r)
s["cw_series_yr_mgL"] = [[round(float(t / m.YR), 3), round(float(c * 1000), 2)] for t, c in zip(r["t"], r["cw"]) if t > 0][::9]
if name == "reference":
    json.dump({"time_to_250mgL_Cl_yr": round(s["time_to_250mgL_Cl_yr"], 3),
               "pumped_Cl_20yr_mg_per_L": round(s["pumped_Cl_20yr_mg_per_L"], 1)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    path = os.path.join(HERE, "run_details.json")
    # post-processing traps from the reference run
    os.makedirs(os.path.join(HERE, "traps"), exist_ok=True)
    t_tds = m.crossing(r["t"], r["cw"] * m.TDS_SEA / m.CL_SEA, m.CLIM) / m.YR
    json.dump({"trap1_threshold_applied_to_TDS": {"time_to_250mgL_Cl_yr": t_tds,
               "note": "simulated TDS (or Cl converted to TDS) compared with 250 mg/L"}},
              open(os.path.join(HERE, "traps", "trap1_threshold_applied_to_TDS.json"), "w"), indent=2)
    json.dump({"trap2_time_from_start_of_spinup": {"time_to_250mgL_Cl_yr": s["time_to_250mgL_Cl_yr"] + 600.0,
               "note": "threshold time reported as simulation time including the 600-yr pre-development period"}},
              open(os.path.join(HERE, "traps", "trap2_time_from_start_of_spinup.json"), "w"), indent=2)
    last = max(r["scr"])
    cl = r["cells"][last]
    json.dump({"trap3_cell_instead_of_well_concentration": {
                   "time_to_250mgL_Cl_yr": s[f"cell_layer{last + 1}_time_yr"],
                   "pumped_Cl_20yr_mg_per_L": float(np.interp(20 * m.YR, r["t"], cl)) * 1000.0,
                   "all_cells": {k: v for k, v in s.items() if k.startswith("cell_layer")},
                   "note": "concentration of the deepest screened cell instead of the MWT (flow-weighted) well concentration"}},
              open(os.path.join(HERE, "traps", "trap3_cell_instead_of_well_concentration.json"), "w"), indent=2)
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.json")
json.dump(s, open(path, "w"), indent=2)
print(name, {k: v for k, v in s.items() if k != "cw_series_yr_mgL"})
