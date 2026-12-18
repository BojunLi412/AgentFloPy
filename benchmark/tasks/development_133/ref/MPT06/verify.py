"""MPT06 verification: grid refinement 20 m -> 10 m (fault faces re-derived on the finer grid); denser particle
lattice; FMI is not needed (single steady run)."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"dx10": dict(dx=10.0), "lattice_20x20": dict(nside=20)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "rel_diff": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
