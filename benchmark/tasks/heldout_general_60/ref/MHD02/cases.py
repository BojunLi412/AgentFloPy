"""Run MHD02 reference, verification and trap cases; write small JSON results only.
usage: python cases.py [all|<case>]"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_monthly_steps": dict(nstp_per_yr=12),
    "verify_upstream_scheme": dict(scheme="UPSTREAM"),
    "trap1_upstream_inflow_temp_default0": dict(tup=0.0),
    "trap2_sfr_no_time_conversion": dict(time_conv=1.0),
    "trap3_rch_missing_from_ssm": dict(rch_ssm=False),
}
names = list(CASES) if len(sys.argv) < 2 or sys.argv[1] == "all" else [sys.argv[1]]
for name in names:
    r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
    if name == "reference":
        json.dump({"outlet_stream_temp_5yr_C": round(r["outlet_stream_temp_5yr_C"], 3),
                   "well_temp_5yr_C": round(r["well_temp_5yr_C"], 3)},
                  open(os.path.join(HERE, "answer.json"), "w"), indent=2)
        # mixing check at the outfall: reach 15 temperature vs flow-weighted mix of reach-14 water and effluent
        out = os.path.join(HERE, "run_details.json")
    else:
        d = "traps" if name.startswith("trap") else "verify"
        os.makedirs(os.path.join(HERE, d), exist_ok=True)
        out = os.path.join(HERE, d, f"{name}.json")
    json.dump(r, open(out, "w"), indent=2)
    print(name, {k: v for k, v in r.items() if k != "reach_temps"})
