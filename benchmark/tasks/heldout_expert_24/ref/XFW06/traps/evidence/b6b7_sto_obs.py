# B7: with an STO package, a stress period without a STEADY-STATE keyword defaults to TRANSIENT
#     (flopy transient={1: True} alone leaves period 1 TRANSIENT).
# B6: GWF OBS 'drawdown' is STRT - head, not (head at end of steady period) - head.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, stokw):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 10.0), nstp=(1, 10), tsmult=(1.0, 1.0))
    n, d = 21, 50.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=50.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-4, **stokw)
    chd = [((0, i, 0), 30.0) for i in range(n)] + [((0, i, n-1), 28.0) for i in range(n)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [((0, 10, 10), -300.0)]})
    flopy.mf6.ModflowUtlobs(gwf, continuous={"obs.csv": [("h", "head", (0, 10, 14)), ("dd", "drawdown", (0, 10, 14))]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    hd = gwf.output.head()
    h_ss = hd.get_data(kstpkper=(0, 0))[0, 10, 14]
    h_end = hd.get_data(kstpkper=(9, 1))[0, 10, 14]
    obs = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    lst = open(os.path.join(ws, "m.lst")).read()
    p1 = "STEADY-STATE" if "STRESS PERIOD 1 IS STEADY-STATE" in lst else ("TRANSIENT" if "STRESS PERIOD 1 IS TRANSIENT" in lst else "?")
    return p1, h_ss, h_end, h_ss - h_end, obs["DD"][-1]
cases = {"steady_state={0:True}, transient={1:True}": dict(steady_state={0: True}, transient={1: True}),
         "transient={1:True} only": dict(transient={1: True}),
         "no period block": dict()}
for i, (k, kw) in enumerate(cases.items()):
    p1, hss, hend, dd, obsdd = model(f"b67_{i}", kw)
    print(f"{k:42s} period1={p1:12s} h_end_p1={hss:8.4f} h_end={hend:8.4f} true_dd={dd:7.4f} OBS_drawdown={obsdd:7.4f}")
