"""MPK07 verification: grid and time-step refinement + MVR/SFR mass balance at the gauge."""
import json, os
import numpy as np, flopy
from model import run, QIN, QP
d = os.path.dirname(os.path.abspath(__file__))
cases = {"ref_dx10": {}, "dx25": dict(dx=25.0), "dx5": dict(dx=5.0), "nstp90": dict(nstp=90, tsmult=1.03)}
out = {k: run(os.path.join(d, "verify", k), **kw) for k, kw in cases.items()}
# balance: gauge = inflow + net groundwater gain + mover inflow (ref run)
ws = os.path.join(d, "verify", "ref_dx10")
cb = flopy.utils.CellBudgetFile(os.path.join(ws, "dw.sfr.cbc"))
t = cb.get_times()[-1]
gwf = sum(np.asarray(cb.get_data(text="GWF", totim=t)[0]["q"]))
frmvr = sum(np.asarray(cb.get_data(text="FROM-MVR", totim=t)[0]["q"]))
out["balance_L_per_s"] = {"inflow": QIN / 86.4, "net_gw_exchange": gwf / 86.4, "from_mvr": frmvr / 86.4,
                          "sum": (QIN + gwf + frmvr) / 86.4, "pump_rate": QP / 86.4}
json.dump(out, open(os.path.join(d, "verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
