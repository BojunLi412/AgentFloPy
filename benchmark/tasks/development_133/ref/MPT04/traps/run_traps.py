"""MPT04 traps: (1) STO ICONVERT left at default 0 (specific yield never used); (2) particles released at the
start of pumping instead of 0.5 yr later; (3) travel time measured from start of pumping, not from release."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"sto_iconvert_0": dict(iconvert=0), "release_at_pumping_start": dict(release="start_pumping"),
                 "travel_time_from_pumping_start": dict(tt_from="pumping")}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info, "shift": {k: abs(a[k] - ref[k]) for k in a},
                 "rel_shift_first_arrival": abs(a["first_arrival_yr"] - ref["first_arrival_yr"]) / ref["first_arrival_yr"]}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
