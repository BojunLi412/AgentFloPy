"""HPT05 verification: (a) alternative uniform 10 m DIS grid; (b) quadtree refined one more level (5 m);
(c) transient GWT over 100 years (100 steps) instead of one long implicit step; (d) mass balance: river
fraction from the GWT budget (SSM_WEL mass out / Q) equals the well-cell concentration."""
import json, os, re
from model import build_run, HERE, P
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"dis_uniform_10m": dict(kind="dis"), "disv_level3_5m": dict(level=3),
                 "gwt_100yr_100steps": dict(gwt_perlen=36525.0, gwt_nstp=100)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "diff": {k: abs(a[k] - ref[k]) for k in a},
                 "rel_diff_time": abs(a["min_travel_time_d"] - ref["min_travel_time_d"]) / ref["min_travel_time_d"]}
txt = open(os.path.join(HERE, "ws", "flow", "gwt.lst")).read()
m = re.findall(r"WEL =\s+([0-9.E+-]+)\s+SSM_WEL", txt)
out["gwt_budget_wel_mass_out_rate"] = float(m[-1]) if m else None
out["fraction_from_budget"] = float(m[-1]) / P["q"] if m else None
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
