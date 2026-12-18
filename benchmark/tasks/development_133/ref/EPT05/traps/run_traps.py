"""EPT05 trap: mixed K units (clay Kv in ft/d, sand in cm/s)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE, KV, POR
ref = json.load(open(os.path.join(HERE, "answer.json")))["travel_time_yr"]
res = {}
for name, kv in {"clay_ft_per_d_not_converted": [KV[0], 0.0028, KV[2], KV[3]],
                 "clay_ft_converted_wrong_direction": [KV[0], 0.0028 / 0.3048, KV[2], KV[3]]}.items():
    a, st, z = build_run(os.path.join(HERE, "traps", "ws_" + name), kv=kv)
    res[name] = {"answer": a, "rel_shift": abs(a["travel_time_yr"] - ref) / ref}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(res)
