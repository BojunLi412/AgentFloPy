"""MHT04 verification: grid (5 m -> 5/3 m, same cell centres) and time-step refinement, advection scheme,
and a water/energy check from the GWE budget."""
import json, os
from model import *
out = {}
for k, kw in {"ref": {}, "dt0.5": dict(dt=0.5), "dx1.667": dict(dx=5.0 / 3), "upstream": dict(scheme="upstream")}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
