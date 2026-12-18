import json, os
from model import run
here = os.path.dirname(os.path.abspath(__file__))
clean = lambda a: {k: v for k, v in a.items() if not k.startswith("_")}
out = {}
for dt in (5.0, 2.0, 1.0):
    out[f"dt={dt}"] = clean(run(os.path.join(here, "verify", f"dt{dt}"), dt=dt)[0])
out["waves_80_14"] = clean(run(os.path.join(here, "verify", "waves"), nwavesets=80, ntrail=14)[0])
# mass balance check of the answered load: infiltrated mass - ET uptake - change in UZT storage
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2)
print(json.dumps(out, indent=1))
