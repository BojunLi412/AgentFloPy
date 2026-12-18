"""EPT01 trap: no EXTEND_TRACKING with a short steady-state period (PRT default stops particles at the end of the simulation)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))["travel_time_yr"]
res = {}
for name, kw in {"no_extend_perlen1d": dict(extend=False, perlen=1.0),
                 "no_extend_perlen365d": dict(extend=False, perlen=365.0)}.items():
    a, st, x = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "status": st, "rel_shift": abs(a["travel_time_yr"] - ref) / ref}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(res)
