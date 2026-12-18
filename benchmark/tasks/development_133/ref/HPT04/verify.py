"""HPT04 verification: standard (non-Newton) formulation, 40x40 release lattice, and a WEL split by MAW-computed
connection flows (alternative formulation of the two-screen well: same flows -> same particle fate)."""
import json, os
import numpy as np, flopy
from model import build_run, HERE
ref = json.load(open(os.path.join(HERE, "answer.json")))
out = {"reference": ref}
for name, kw in {"no_newton": dict(newton=False), "lattice_40x40": dict(nside=40)}.items():
    a, info = build_run(os.path.join(HERE, "ws_verify_" + name), **kw)
    out[name] = {"answer": a, "diff": {k: abs(a[k] - ref[k]) for k in a}}
# MAW connection flows from the reference budget
cbc = flopy.utils.CellBudgetFile(os.path.join(HERE, "ws", "gwf.cbc"), precision="double")
maw = cbc.get_data(text="MAW")[0]
out["maw_connection_flows_m3d"] = {"node_" + str(int(n)): float(q) for n, q in zip(maw["node"], maw["q"])}
qs = [float(q) for q in maw["q"]]
f_up = qs[0] / sum(qs)
a, info = build_run(os.path.join(HERE, "ws_verify_wel_maw_split"), well="wel_custom", f_upper=f_up)
out["wel_with_maw_connection_split"] = {"f_upper": f_up, "answer": a, "diff": {k: abs(a[k] - ref[k]) for k in a}}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
