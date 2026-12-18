"""MPK01 verification: horizontal, vertical and time-step refinement (all must stay within tol/2)."""
import json, os
from model import run
d = os.path.dirname(os.path.abspath(__file__))
cases = {
    "ref": {},
    "dx1": dict(dx=1.0),
    "dx5": dict(dx=5.0),
    "dx10": dict(dx=10.0),
    "growth1.1": dict(growth=1.1),
    "extent25km": dict(extent=25000.0),
    "vert_fine_nA6_nC1_8_nC2_12": dict(nA=6, nC1=8, nC2=12),
    "vert_coarse_nA1_nC1_1_nC2_1": dict(nA=1, nC1=1, nC2=1),
    "nstp120": dict(nstp=120, tsmult=1.05),
}
out = {k: run(os.path.join(d, "verify", k), **kw) for k, kw in cases.items()}
json.dump(out, open(os.path.join(d, "verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
