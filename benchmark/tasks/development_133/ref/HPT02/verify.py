"""HPT02 verification: (a) water balance of the answered area: contributing area x recharge must equal the well
rate when all pumped water is recharge (river is downstream and gaining); (b) grid refinement 25 m -> 12.5 m
(one particle per 12.5 m cell); (c) 4 particles per 25 m cell."""
import json, os
from model import build_run, HERE, P, INCH, YR
ref = json.load(open(os.path.join(HERE, "answer.json")))
R = P["rch_in"] * INCH / YR
out = {"reference": ref, "Q_over_R_ha": P["q"] / R / 1e4,
       "area_balance_rel_err": abs(ref["contributing_area_ha"] - P["q"] / R / 1e4) / (P["q"] / R / 1e4)}
for name, kw in {"dx12.5": dict(dx=12.5), "sub2": dict(sub=2)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "info": info, "rel_diff": {k: abs(a[k] - ref[k]) / ref[k] for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
