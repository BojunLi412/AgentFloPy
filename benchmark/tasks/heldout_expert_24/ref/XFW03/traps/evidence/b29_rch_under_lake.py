# B29: array-based recharge (RCHA, IRCH default = layer 1) over columns whose layer-1 cell is IDOMAIN 0
#      (e.g. the cells occupied by a LAK lake) is applied to the highest active cell below unless FIXED_CELL is
#      given -> precipitation over the lake is counted twice (LAK RAINFALL + recharge to the aquifer under it).
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, **rchkw):
    sim, gwf = newsim(ws)
    idom = np.ones((2, 5, 5), int); idom[0, 1:4, 1:4] = 0          # 3x3 lake footprint removed from layer 1
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=5, ncol=5, delr=100.0, delc=100.0, top=20.0, botm=[10.0, 0.0], idomain=idom)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, 0), 15.0)])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.001, **rchkw)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
    run(sim)
    d = gwf.output.budget().get_data(text="RCHA")[0]
    return d["q"].sum(), len(d), sorted(set((n - 1) // 25 + 1 for n in d["node"]))
print("cells with recharge in layer-1 area: 25 total, 9 of them IDOMAIN=0 (lake)")
for lab, kw in {"RCHA default": {}, "RCHA FIXED_CELL": {"fixed_cell": True}}.items():
    q, n, lays = model("b29_" + lab.split()[-1], **kw)
    print(f"{lab:18s} total recharge {q:8.2f} (25 cells x 10 = 250 if lake cells included, 160 if not)  entries {n}  layers {lays}")
