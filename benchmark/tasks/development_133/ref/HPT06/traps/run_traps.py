"""HPT06 traps: (1) recharge left as a distributed source (no IFLOWFACE = -1); (2) no EXTEND_TRACKING: particles
stop at the end of the 3-year flow simulation; (3) bulk density in kg/m3 used directly with Kd in L/kg;
(4) travel time measured from the start of the simulation instead of each particle's release time."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"recharge_distributed_no_iflowface": dict(iflowface=False), "no_extend_tracking": dict(extend=False),
                 "bulk_density_kg_m3_not_converted": dict(rho_conv=1.0), "travel_time_from_t0": dict(tt_from="zero")}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info, "rel_shift": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
