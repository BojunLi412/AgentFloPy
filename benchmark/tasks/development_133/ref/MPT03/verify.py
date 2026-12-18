"""MPT03 verification: alternative uniform 12.5 m DIS grid; DISV refined one more level (6.25 m) in the creek band."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"dis_uniform_12.5m": dict(grid="dis"), "disv_level3_6.25m": dict(level=3)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": {k: (int(v) if k == "ncell" else v) for k, v in info.items()},
                 "diff": {k: abs(a[k] - ref[k]) for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
