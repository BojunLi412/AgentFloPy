# B13: WEL in a convertible cell: standard formulation -> when the cell goes dry the well rate is
#      silently dropped (and the cell is removed); NEWTON -> the full rate keeps being extracted with
#      the head below the cell bottom unless AUTO_FLOW_REDUCE is given.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, newton, afr=None, rate=-2500.0):
    sim, gwf = newsim(ws, newton=newton, complexity="complex")
    n, d = 21, 50.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=n, ncol=n, delr=d, delc=d, top=20.0, botm=[0.0, -30.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[10.0, 0.5], k33=[1.0, 0.05])
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    chd = [((0, i, j), 10.0) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    kw = {} if afr is None else {"auto_flow_reduce": afr}
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 10, 10), rate)], **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="WEL")[0]["q"].sum()
    return h[0, 10, 10], h[1, 10, 10], q
for lab, kw in {"standard": dict(newton=False), "newton": dict(newton=True), "newton+AUTO_FLOW_REDUCE 0.1": dict(newton=True, afr=0.1)}.items():
    h1, h2, q = model("b13_" + lab.replace(" ", "_").replace("+", "_"), **kw)
    print(f"{lab:30s} head L1 well cell {h1:12.4f}  head L2 {h2:9.4f}  WEL flow actually extracted {q:10.2f} (specified -2500)")
