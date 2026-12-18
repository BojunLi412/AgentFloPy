"""MPT03 traps: (1) creek cells are weak sinks; without a stop zone (or weak-sink stop) particles pass under the
creek and are counted elsewhere; (2) spring-fed creek modelled with RIV (can lose water) instead of DRN."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"no_stop_zone_weak_sink_pass_through": dict(stopzone=False),
                 "creek_as_RIV_not_DRN": dict(bc="riv")}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": {k: (int(v) if k == "ncell" else v) for k, v in info.items()},
                 "shift": {k: abs(a[k] - ref[k]) for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
