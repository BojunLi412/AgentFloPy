"""MPT04 verification: time-step refinement (24 / 72 / 480 uniform steps vs 120 geometric), grid refinement
(20 m -> 10 m), denser release line (241 particles)."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"nstp24_uniform": dict(nstp=24, tsmult=1.0), "nstp72_uniform": dict(nstp=72, tsmult=1.0),
                 "nstp480_uniform": dict(nstp=480, tsmult=1.0), "dx10": dict(dx=10.0),
                 "npt241": dict(npt=241)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "diff": {k: abs(a[k] - ref[k]) for k in a},
                 "rel_diff_first_arrival": abs(a["first_arrival_yr"] - ref["first_arrival_yr"]) / ref["first_arrival_yr"]}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
