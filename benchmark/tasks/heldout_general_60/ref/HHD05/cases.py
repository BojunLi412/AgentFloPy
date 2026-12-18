"""HHD05 reference, verification and trap cases (small JSON outputs only).  usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_dt_quarter_day": dict(steps_per_day=4),
    "trap1_lke_ext_inflow_temp_default0": dict(tin=0.0),
    "trap2_lak_no_time_conversion": dict(time_conv=1.0),
    "trap3_bedleak_entered_as_K": dict(bedleak=0.1),
    "trap4_solid_heat_capacity_kJ_as_J": dict(cps=0.85),
    "sens_chd_inflow_missing_from_ssm": dict(chd_ssm=False),
    "sens_lakebed_ktf_in_W": dict(ktf_unit=1.0),
}
name = sys.argv[1]
r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
if name == "reference":
    json.dump({"pond_temp_3yr_C": round(r["pond_temp_3yr_C"], 3), "well_temp_3yr_C": round(r["well_temp_3yr_C"], 3),
               "seepage_m3_per_d": round(r["seepage_m3d"], 1)}, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    path = os.path.join(HERE, "run_details.json")
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.json")
json.dump(r, open(path, "w"), indent=2)
print(name, r)
