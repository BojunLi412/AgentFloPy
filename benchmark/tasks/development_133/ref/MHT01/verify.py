"""MHT01 verification: grid/time refinement, advection scheme, and an energy-balance check of the GWE run."""
import json, os
from model import *
out = {}
for k, kw in {"ref": {}, "fine_dx1.667_dt2.5": dict(dx=5.0 / 3, dt=2.5), "dt2.5": dict(dt=2.5),
              "dx1.667": dict(dx=5.0 / 3), "upstream": dict(scheme="upstream")}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
