"""MPT02 verification: grid refinement (20 m -> 10 m), standard vs Newton formulation, denser particle lattice."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"dx10": dict(DX=10.0), "no_newton": dict(newton=False), "lattice_40x40": dict(nside=40),
                 "wel_equal_split_instead_of_maw": dict(well="wel_equal")}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "diff": {k: abs(a[k] - ref[k]) for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
