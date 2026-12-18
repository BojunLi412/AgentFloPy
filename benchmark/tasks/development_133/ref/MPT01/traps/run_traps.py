"""MPT01 traps: (1) PRT default lets particles pass through weak-sink well cells; (2) aquifer treated as
confined (NPF ICELLTYPE default 0); (3) no EXTEND_TRACKING with a 1-day steady period."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"weak_sink_pass_through": dict(stop_weak=False),
                 "icelltype_confined": dict(icelltype=0),
                 "no_extend_tracking_perlen_1d": dict(extend=False, perlen=1.0),
                 "no_extend_tracking_perlen_10yr": dict(extend=False, perlen=3652.5)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info,
                 "shift": {k: abs(a[k] - ref[k]) for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
