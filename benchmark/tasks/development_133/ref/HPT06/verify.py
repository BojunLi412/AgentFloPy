"""HPT06 verification: grid refinement 10 m -> 5 m; denser release lattice (16x16); FMI equivalence is not
needed (steady flow). Also check retardation scaling: without retardation the median time is lower by a factor
between 1/R1 and 1/R2."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"dx5": dict(dx=5.0), "lattice_16x16": dict(nside=16), "no_retardation": dict(retard=False)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "rel_diff": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
