"""MHD05 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_dt15min": dict(steps_per_day=96),
    "verify_dt1h": dict(steps_per_day=24),
    "verify_grid_d0.5": dict(d=0.5),
    "trap1_mwe_temperature_instead_of_rate": dict(inj_rate_temp=False),
    "trap2_solid_heat_capacity_kJ_as_J": dict(cps=0.85),
}
name = sys.argv[1]
r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
if name == "reference":
    json.dump({"pumped_temp_end_C": round(r["pumped_temp_end_C"], 3),
               "heat_recovery_fraction": round(r["heat_recovery_fraction"], 4)},
              open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    path = os.path.join(HERE, "run_details.json")
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.json")
json.dump(r, open(path, "w"), indent=2)
print(name, r)
