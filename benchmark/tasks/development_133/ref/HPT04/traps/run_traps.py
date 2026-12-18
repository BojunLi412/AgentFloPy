"""HPT04 traps: (1) old well modelled as a WEL in the lower aquifer only (ignoring the upper screen across the
aquitard); (2) wetland DRN cells are weak sinks and PRT passes particles through them unless a stop zone /
weak-sink stop is used; (3) US gpm converted with imperial gallons; (4) specific yield used as PRT porosity."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"well_lower_screen_only_WEL": dict(well="wel_lower_only"),
                 "wetland_no_stop_zone": dict(stopzone=False),
                 "gpm_imperial": dict(gpm=0.00454609 * 1440),
                 "specific_yield_as_porosity": dict(por_key="sy")}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "shift": {k: abs(a[k] - ref[k]) for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
