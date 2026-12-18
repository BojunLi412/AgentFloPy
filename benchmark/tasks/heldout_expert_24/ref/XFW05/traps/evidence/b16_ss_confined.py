# B16: STO default: a convertible cell under water-table conditions releases specific storage over its saturated
#      thickness in addition to specific yield; SS_CONFINED_ONLY (= MODFLOW-2005/USG LPF behaviour) releases Sy only.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, sscon):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 30.0), nstp=(1, 10), tsmult=(1.0, 1.0))
    n = 21
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=50.0, delc=50.0, top=60.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=2.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-3, sy=0.04, ss_confined_only=sscon, steady_state={0: True}, transient={1: True})
    chd = [((0, i, j), 20.0) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [((0, 10, 10), -150.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    return 20.0 - gwf.output.head().get_data()[0, 10, 13]
for lab, sc in (("default (Ss acts under water-table conditions)", False), ("SS_CONFINED_ONLY", True)):
    print(f"{lab:48s} drawdown 150 ft from the well after 30 d: {model('b16_%d' % sc, sc):.4f} ft  (Sy 0.04, Ss 1e-3/ft, b_sat 20 ft)")
