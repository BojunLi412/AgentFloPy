"""Run one named MHD01 case (reference, verification or trap) and store its result JSON.
usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": ("ws", {}),
    "verify_d6.67": ("verify/ws_d6.67", dict(d=20.0 / 3.0)),
    "verify_dt_half_month": ("verify/ws_dt", dict(nstp_per_yr=24)),
    "verify_no_vsc": ("verify/ws_novsc", dict(use_vsc=False)),
    "trap1_no_ssm_injection": ("traps/trap1_no_ssm_injection", dict(inj_ssm=False)),
    "trap2_vsc_tref_20C": ("traps/trap2_vsc_tref_20C", dict(tref=20.0)),
    "trap3_bulk_lambda_as_kts": ("traps/trap3_bulk_lambda_as_kts", dict(kts_from_bulk=False)),
}
name = sys.argv[1]
ws, kw = CASES[name]
r = m.run(os.path.join(m.WSROOT, ws), **kw)
out = os.path.join(HERE, "traps" if name.startswith("trap") else "verify", f"{name}.json")
if name == "reference":
    out = os.path.join(HERE, "run_details.json")
    json.dump({"production_temp_20yr_C": round(r["production_temp_20yr_C"], 3),
               "head_rise_obs_20yr_m": round(r["head_rise_obs_20yr_m"], 4)}, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
os.makedirs(os.path.dirname(out), exist_ok=True)
json.dump(r, open(out, "w"), indent=2)
print(name, r)
