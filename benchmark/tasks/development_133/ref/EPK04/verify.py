import json, os
from model import run, analytic
here = os.path.dirname(os.path.abspath(__file__))
out = {}
for dt in (0.5, 0.1, 0.05):
    out[f"dt={dt}"] = run(os.path.join(here, "verify", f"dt{dt}"), dt=dt)
out["nwavesets=80,ntrail=14"] = run(os.path.join(here, "verify", "waves"), nwavesets=80, ntrail=14)
a = analytic()
out["analytic_kinematic_wave_d"] = a[0]
out["analytic_without_surfdep_offset_d"] = a[1]
for t in ("eps_3_plus_2lambda", "eps_mualem"):
    out["trap_" + t] = run(os.path.join(here, "verify", t), trap=t)
# eps = lambda (0.5) or 1/lambda (2) used directly makes MF6 stop with an error (UZF requires 3.5<=eps<=14) (not silent), so it is not listed
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
