# B2: MAW FLOW_CORRECTION is off by default: when the well head is below a connection's
# screen bottom, inflow from that connection keeps growing with (h_cell - h_well).
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, flowcorr, rate=-6000.0, newton=False):
    sim, gwf = newsim(ws, newton=newton)
    n, d = 41, 20.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=n, ncol=n, delr=d, delc=d, top=0.0, botm=[-20.0, -25.0, -65.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[20.0, 0.01, 10.0], k33=[2.0, 0.001, 1.0])
    flopy.mf6.ModflowGwfic(gwf, strt=-5.0)
    chd = [((k, i, j), -5.0) for k in (0, 2) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    c = n // 2
    flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, flow_correction=flowcorr,
        head_filerecord="maw.hds", budget_filerecord="maw.cbc",
        packagedata=[(0, 0.2, -65.0, -5.0, "THIEM", 2, "pw")],
        connectiondata=[(0, 0, (0, c, c), 0.0, -20.0, 0.0, 0.0), (0, 1, (2, c, c), -25.0, -65.0, 0.0, 0.0)],
        perioddata=[(0, "rate", rate)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    hw = flopy.utils.HeadFile(os.path.join(ws, "maw.hds"), text="HEAD").get_data().ravel()[0]
    h = gwf.output.head().get_data()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "maw.cbc"))
    q = cbc.get_data(text="GWF")[-1]["q"]
    return hw, h[0, c, c], h[2, c, c], q
for fc in (False, True):
    hw, h1, h3, q = model(f"b2_fc{int(fc)}", fc)
    print(f"flow_correction={fc}: well head {hw:8.3f}  cell L1 {h1:8.3f}  cell L3 {h3:8.3f}  conn flows {q}  upper share {q[0]/q.sum()*100:5.1f}%")
print("--- higher rate")
for fc in (False, True):
    hw, h1, h3, q = model(f"b2_fc{int(fc)}_hi", fc, rate=-9000.0)
    print(f"flow_correction={fc}: well head {hw:8.3f}  cell L1 {h1:8.3f}  cell L3 {h3:8.3f}  conn flows {q}  upper share {q[0]/q.sum()*100:5.1f}%")
