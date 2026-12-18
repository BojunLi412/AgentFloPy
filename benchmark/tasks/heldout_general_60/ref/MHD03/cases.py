"""Run one MHD03 case (reference / verification / trap); write small JSON results only.
usage: python cases.py <case>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as m
CASES = {
    "reference": {},
    "verify_fine_dx5_dz0.5": dict(dx=5.0, dz=0.5, dt=15.0),
    "verify_dt10d": dict(dt=10.0),
    "verify_300yr": dict(years=300.0),
    "trap1_ghb_density_not_linked": dict(ghb_density=False),
    "trap2_ghb_missing_from_ssm": dict(ghb_ssm=False),
    "trap3_ath2_default_equals_ath1": dict(ath2=m.ATH),
}
name = sys.argv[1]
r = m.run(os.path.join(m.WSROOT, name), **CASES[name])
if name == "reference":
    json.dump({k: round(v, 3) for k, v in r.items()}, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    out = os.path.join(HERE, "run_details.json")
else:
    d = os.path.join(HERE, "traps" if name.startswith("trap") else "verify")
    os.makedirs(d, exist_ok=True)
    out = os.path.join(d, f"{name}.json")
json.dump(r, open(out, "w"), indent=2)
print(name, r)
