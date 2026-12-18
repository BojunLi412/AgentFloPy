# B20: NPF PERCHED is off by default: leakage from a perched layer into an underlying dewatered
#      convertible cell is driven by (h_upper - h_lower) instead of (h_upper - bottom of upper cell)
#      (MODFLOW-2005 LPF applied this vertical-flow correction by default; NOVFC switched it off).
# B8: NPF VARIABLECV is off by default: vertical conductance uses full cell thickness, constant in time
#      (MODFLOW-2005 LPF default used the saturated thickness of a water-table cell; CONSTANTCV switched it off).
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, **npfopt):
    sim, gwf = newsim(ws)
    n, d = 21, 50.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=40.0, botm=[22.0, 20.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 1, 1], k=[5.0, 0.01, 20.0], k33=[0.5, 0.001, 2.0], **npfopt)
    flopy.mf6.ModflowGwfic(gwf, strt=[30.0, 21.0, 8.0])
    chd = [((2, i, j), 8.0) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    chd += [((0, i, j), 25.0) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.001)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    h = gwf.output.head().get_data()
    fja = gwf.output.budget().get_data(text="FLOW-JA-FACE")[0]
    return h[0, 10, 10], h[1, 10, 10], h[2, 10, 10]
for lab, kw in {"default": {}, "PERCHED": {"perched": True}, "VARIABLECV": {"cvoptions": [(True, None)]},
                "VARIABLECV DEWATERED": {"cvoptions": [(True, "dewatered")]}, "PERCHED+VARIABLECV DEWATERED": {"perched": True, "cvoptions": [(True, "dewatered")]}}.items():
    try:
        h = model("b20_" + lab.replace(" ", "_").replace("+", "_"), **kw)
        print(f"{lab:30s} centre heads L1 {h[0]:8.4f}  L2 {h[1]:8.4f}  L3 {h[2]:8.4f}")
    except RuntimeError:
        print(f"{lab:30s} MF6 FAILED (floating overflow / no convergence)")
