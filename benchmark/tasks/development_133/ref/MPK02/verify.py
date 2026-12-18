import json, os, numpy as np
from model import run, clean
here = os.path.dirname(os.path.abspath(__file__))
vr = lambda n: os.path.join(here, "verify_runs", n)
out = {"reference_dt1": run(vr("ref")), "dt0.5": run(vr("dt05"), dt=0.5), "dt5": run(vr("dt5"), dt=5.0),
       "no_pumping_baseline": run(vr("nopump"), pump=False)}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2, default=float)
print(json.dumps(out, indent=1, default=float))
