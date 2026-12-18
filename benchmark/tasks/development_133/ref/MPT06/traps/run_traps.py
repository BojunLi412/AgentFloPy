"""MPT06 traps: (1) fault HFB placed only on column-to-column faces of the staircase (row-to-row faces crossed by
the oblique trace left open); (2) fault-gouge K in ft/d not converted to m/d before dividing by the width in m."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
res = {}
for name, kw in {"hfb_column_faces_only": dict(faces="x_only"), "fault_k_ftd_not_converted": dict(ft=1.0)}.items():
    a, info = build_run(os.path.join(HERE, "traps", "ws_" + name), **kw)
    res[name] = {"answer": a, "info": info, "rel_shift": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
    json.dump(res[name], open(os.path.join(HERE, "traps", name + ".json"), "w"), indent=1)
print(json.dumps(res, indent=1))
