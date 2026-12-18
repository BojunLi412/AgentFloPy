"""HHD04 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_dt_half_day": dict(steps_per_day=2),
    "verify_grid_d2.5": dict(d=2.5),
    "sens_no_buoyancy": dict(use_buy=False),
    "sens_no_viscosity": dict(use_vsc=False),
    "trap1_drhodT_entered_as_beta": dict(drhodc=-m.BETA_T),
    "trap2_mwe_temperature_instead_of_rate": dict(inj_rate=False),
    "sens_vsc_reference_20C": dict(tref_vsc=20.0),
    "sens_volumetric_heat_capacity_to_solids": dict(cvol_mode="wrong"),
}
name = sys.argv[1]
r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
if name == "reference":
    json.dump({"recovery_efficiency_cycle2": round(r["eff_cycle2"], 4),
               "production_temp_end_cycle2_C": round(r["tprod_end_cycle2"], 3)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    path = os.path.join(HERE, "run_details.json")
    os.makedirs(os.path.join(HERE, "traps"), exist_ok=True)
    json.dump({"eff_cycle2": r["eff_cycle2_topcell"], "tprod_end_cycle2": r["tprod_end_cycle2_topcell"],
               "note": "top aquifer cell of the well column used instead of the MWE well temperature"},
              open(os.path.join(HERE, "traps", "trap3_top_well_cell_instead_of_mwe.json"), "w"), indent=2)
    json.dump({"eff_cycle2": r["eff_cycle2_ref0C"], "tprod_end_cycle2": r["tprod_end_cycle2"],
               "note": "efficiency computed with absolute temperatures (relative to 0 degC) instead of 15 degC"},
              open(os.path.join(HERE, "traps", "trap4_efficiency_relative_to_0C.json"), "w"), indent=2)
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.json")
json.dump(r, open(path, "w"), indent=2)
print(name, r)
