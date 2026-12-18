"""MHT02 verification: time-step and grid refinement, advection scheme, and an energy balance of the stream:
T_out from the SFE budget terms (inflow energy + GWF exchange + conduction - storage)."""
import json, os
import numpy as np
import flopy
from model import *
out = {}
for k, kw in {"ref": {}, "dt0.125": dict(dt=0.125), "dx10_dt0.125": dict(dx=10.0, dt=0.125),
              "upstream": dict(scheme="upstream")}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
# stream energy budget at the last step (ref run)
cb = flopy.utils.CellBudgetFile(os.path.join(HERE, "v_ref", "gwe.sfe.cbc"), precision="double")
terms = {}
for t in cb.get_unique_record_names():
    t = t.decode().strip()
    d = cb.get_data(text=t)[-1]
    terms[t] = float(np.sum(d["q"]))
out["sfe_budget_last_step_J_per_d"] = terms
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
