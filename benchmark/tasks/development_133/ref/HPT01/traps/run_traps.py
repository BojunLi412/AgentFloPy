"""HPT01 traps (q_min recomputed by bisection for each): (1) domestic-well cell is a weak sink and PRT lets
particles pass through by default; (2) aquifer left confined (ICELLTYPE 0); (3) river modelled as constant head
at stage instead of RIV with the silty-bed conductance; (4) west-zone K in ft/d not converted."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import qmin, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))["q_min_m3_per_d"]
res = {}
for name, kw in {"weak_sink_pass_through": dict(stop_weak=False, count="terminated"),
                 "icelltype_confined": dict(icelltype=0), "river_as_chd": dict(river="chd"),
                 "k_west_ftd_not_converted": dict(ft=1.0)}.items():
    q, hist = qmin(os.path.join(HERE, "traps", "ws_tmp"), **kw)
    res[name] = {"q_min_m3_per_d": q, "rel_shift": abs(q - ref) / ref}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
