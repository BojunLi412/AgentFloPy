"""EPT03 trap: pumping rate given in L/s (12 L/s = 1036.8 m3/d)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))["mean_travel_time_d"]
res = {}
for name, kw in {"Q_Lps_as_m3d_x86400_over_1e3_wrong": dict(q_m3d=-12.0 * 3.6 * 24 / 10.0),  # L/s -> m3/d off by 10
                 "Q_Lps_read_as_m3_per_hour": dict(q_m3d=-12.0 * 24.0)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "rel_shift": abs(a["mean_travel_time_d"] - ref) / ref}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(res)
