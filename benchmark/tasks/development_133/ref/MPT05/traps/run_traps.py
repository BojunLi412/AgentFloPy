"""MPT05 traps: (1) aquifer left confined (ICELLTYPE 0) -> full 45 m thickness used for velocity; (2) anisotropy
axes swapped (K and K22); (3) MGD converted with imperial gallons."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"icelltype_confined": dict(icelltype=0), "anisotropy_axes_swapped": dict(kswap=True),
                 "mgd_imperial_gallons": dict(mgd=4546.09)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "rel_shift": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
