"""MPT02 traps: (1) recharge left as a distributed source (no IFLOWFACE=-1 top-face assignment);
(2) clay vertical K given in ft/d not converted."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"recharge_distributed_no_iflowface": dict(iflowface=False),
                 "clay_kv_ftd_not_converted": dict(kv_conv=1.0)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info, "shift": {k: abs(a[k] - ref[k]) for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
