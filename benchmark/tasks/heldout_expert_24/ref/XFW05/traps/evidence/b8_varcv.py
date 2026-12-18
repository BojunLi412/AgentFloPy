# B8: NPF vertical conductance default = constant, from FULL cell thicknesses (MF2005 LPF CONSTANTCV
#     behaviour). VARIABLECV uses the saturated thickness of a partially saturated upper cell.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, **npfopt):
    sim, gwf = newsim(ws)
    n, d = 31, 50.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=n, ncol=n, delr=d, delc=d, top=60.0, botm=[0.0, -40.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[2.0, 20.0], k33=[0.02, 2.0], **npfopt)
    flopy.mf6.ModflowGwfic(gwf, strt=[20.0, 20.0])
    chd = [((k, i, j), 20.0) for k in (0, 1) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((1, 15, 15), -3000.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    h = gwf.output.head().get_data()
    return h[0, 15, 15], h[1, 15, 15], h[1, 15, 20]
for lab, kw in {"default (constant CV, full thickness)": {}, "VARIABLECV": {"cvoptions": [(True, None)]}}.items():
    h = model("b8_" + lab.split()[0], **kw)
    print(f"{lab:40s} L1 centre {h[0]:8.4f}  L2 centre {h[1]:8.4f}  L2 250 m away {h[2]:8.4f}  -> dd L2 {20-h[1]:.4f}, {20-h[2]:.4f}")
