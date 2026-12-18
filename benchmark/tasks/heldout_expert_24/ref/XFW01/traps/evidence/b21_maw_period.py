# B21: Advanced-package PERIOD blocks are incremental: a MAW well not listed in a later PERIOD block
#      keeps its previous rate (unlike WEL, whose PERIOD block replaces the whole list).
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, pkg):
    sim, gwf = newsim(ws, nper=3, perlen=(10.0, 10.0, 10.0), nstp=(1, 1, 1), tsmult=(1, 1, 1))
    n, d = 21, 50.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=0.0, botm=[-30.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, transient={0: True})
    chd = [((0, i, j), 0.0) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    A, B = (0, 10, 6), (0, 10, 14)
    if pkg == "WEL":   # schedule: P1 A,B pump; P2 only A listed; P3 only B listed
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [(A, -500.0), (B, -500.0)], 1: [(A, -500.0)], 2: [(B, -500.0)]})
    else:
        flopy.mf6.ModflowGwfmaw(gwf, budget_filerecord="maw.cbc",
            packagedata=[(0, 0.15, -30.0, 0.0, "THIEM", 1), (1, 0.15, -30.0, 0.0, "THIEM", 1)],
            connectiondata=[(0, 0, A, 0.0, -30.0, 0.0, 0.0), (1, 0, B, 0.0, -30.0, 0.0, 0.0)],
            perioddata={0: [(0, "rate", -500.0), (1, "rate", -500.0)], 1: [(0, "rate", -500.0)], 2: [(1, "rate", -500.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    cbc = gwf.output.budget()
    t = "WEL" if pkg == "WEL" else "MAW"
    return [cbc.get_data(kstpkper=(0, p), text=t)[0]["q"].sum() for p in range(3)]
for p in ("WEL", "MAW"):
    print(p, "total extraction per period (P1 both listed; P2 only A listed; P3 only B listed):", np.round(model("b21_" + p, p), 2))
