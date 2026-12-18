"""MHT05 verification: time-step and grid refinement (5 -> 5/3 m, same cell centres), advection scheme, and
an energy check: MWE produced temperature vs flow-weighted average of the two production-cell temperatures."""
import json, os
import numpy as np
import flopy
from model import *
import sys
out = {}
if "--check-only" in sys.argv:
    out = json.load(open(os.path.join(HERE, "verification.json")))
for k, kw in {"ref": {}, "dt2.5": dict(dt=2.5), "upstream": dict(scheme="upstream"), "dx1.667": dict(dx=5.0 / 3)}.items():
    if k not in out:
        out[k] = run(os.path.join(HERE, "v_" + k), **kw)
# flow-weighted cell temperatures at the production well (ref run)
ws = os.path.join(HERE, "v_ref")
cb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"), precision="double")
maw = cb.get_data(text="MAW")[-1]
ucn = flopy.utils.HeadFile(os.path.join(ws, "gwe.ucn"), text="TEMPERATURE", precision="double")
T = ucn.get_data(totim=TIMES[1]).ravel()
pro = maw[maw["q"] < 0]    # GWF-side MAW term: negative = aquifer loses water to the well (production)
nodes = pro["node"] - 1
out["flow_weighted_cells_3yr_C"] = float(np.sum(pro["q"] * T[nodes]) / np.sum(pro["q"]))
out.pop("flow_weighted_cells_3yr_C_note", None)
out["mwe_3yr_C"] = out["ref"]["produced_temp_3yr_C"]
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
