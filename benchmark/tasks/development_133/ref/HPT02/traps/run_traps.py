"""HPT02 traps: (1) recharge left as a distributed cell source (no IFLOWFACE = -1); (2) upper sand left
confined (ICELLTYPE default 0); (3) recharge 10 in/yr mis-converted (in -> cm); (4) specific yield used as
the PRT porosity."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"recharge_distributed_no_iflowface": dict(iflowface=False),
                 "upper_sand_icelltype_0": dict(icelltype=0),
                 "recharge_inch_taken_as_cm": dict(inch=0.01),
                 "specific_yield_as_porosity": dict(por_key="sy")}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info, "rel_shift": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
