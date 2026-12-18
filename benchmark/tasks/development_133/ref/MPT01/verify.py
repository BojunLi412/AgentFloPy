"""MPT01 verification: FMI (separate flow run) vs GWF-PRT exchange; standard (non-Newton) formulation;
denser particle lattice (sensitivity only, the answer is defined on the 16x16 lattice)."""
import json, os
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"fmi_two_simulations": dict(fmi=True), "no_newton": dict(newton=False),
                 "lattice_32x32": dict(nper_side=32)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "abs_diff": {k: abs(a[k] - ref[k]) for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
