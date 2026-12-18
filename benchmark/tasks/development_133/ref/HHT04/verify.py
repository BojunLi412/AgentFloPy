"""HHT04 verification: time-step halving, grid refinement 5 -> 5/3 m (river row and well centre coincide),
advection scheme, and a check that the MWE temperature equals the flow-weighted temperature of the two
screened cells; also the fraction of the well water supplied by river leakage."""
import json, os
import numpy as np
import flopy
from model import *
out = {}
for k, kw in {"ref": {}, "dt0.5": dict(dt=0.5), "upstream": dict(scheme="upstream"), "dx1.667": dict(dx=5.0 / 3)}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
    print(k, out[k], flush=True)
ws = os.path.join(HERE, "v_ref")
cb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"), precision="double")
maw = cb.get_data(text="MAW")[-1]
sfr = cb.get_data(text="SFR")[-1]
T = flopy.utils.HeadFile(os.path.join(ws, "gwe.ucn"), text="TEMPERATURE", precision="double").get_data(totim=TIMES[1]).ravel()
out["flow_weighted_cells_120d_C"] = float(np.sum(maw["q"] * T[maw["node"] - 1]) / np.sum(maw["q"]))
out["river_leakage_m3_per_d"] = float(np.sum(sfr["q"]))
out["well_rate_m3_per_d"] = QW
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
