"""MPK07 trap runs."""
import json, os, sys
d = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(d))
from model import run
TOL = {"gauge_flow_L_per_s": ("rel", 0.03), "well_water_level_m": ("abs", 0.15)}
ref = json.load(open(os.path.join(os.path.dirname(d), "answer.json")))
res = {}
for name in ["cell_head", "iconvert0"]:
    a = {k: v for k, v in run(os.path.join(d, name), trap=name).items() if not k.startswith("_")}
    sh = {k: a[k] - ref[k] for k in a}
    res[name] = {"answer": a, "shift": sh,
                 "shift_over_tol": {k: abs(sh[k]) / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1)) for k in a}}
json.dump(res, open(os.path.join(d, "trap_results.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
