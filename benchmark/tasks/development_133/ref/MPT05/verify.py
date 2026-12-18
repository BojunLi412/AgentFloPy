"""MPT05 verification: (a) forward tracking (unreversed FMI) of particles placed on the axis at the answered
distances -> arrival times should be 2 and 10 yr; (b) grid refinement 20 m -> 10 m; (c) denser release ring."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
a, _ = build_run(os.path.join(HERE, "ws_verify_forward"), method="forward",
                 kw_dist=(ref["tot_distance_2yr_m"], ref["tot_distance_10yr_m"]))
out["forward_check"] = a
for name, kw in {"dx10": dict(dx=10.0), "nface20": dict(nface=20)}.items():
    b, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": b, "rel_diff": {k: abs(b[k] - ref[k]) / ref[k] for k in b}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
