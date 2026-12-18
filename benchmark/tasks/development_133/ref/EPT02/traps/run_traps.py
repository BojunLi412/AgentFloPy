"""EPT02 trap: recharge unit conversion (mm/yr)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE, YR
ref = json.load(open(os.path.join(HERE, "answer.json")))["travel_time_yr"]
res = {}
for name, kw in {"rch_mm_as_cm": dict(rch=0.0180 / YR),  # 180 mm read as 18 mm
                 "rch_not_converted_from_per_year": dict(rch=0.180)}.items():
    a, st, x = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "status": st, "rel_shift": abs(a["travel_time_yr"] - ref) / ref}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(res)
