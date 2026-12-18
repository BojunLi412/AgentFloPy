# B11: after a steady-state stress period, UZF restarts the unsaturated zone in the first
#      transient period with the user THTI (uniform), not with the profile in equilibrium with the
#      steady infiltration (MODFLOW-2005 UZF1 behaviour). With the same FINF in both periods the
#      water-table recharge collapses and recovers unless THTI is the equilibrium water content.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
finf, vks, thtr, thts, eps = 0.002, 0.5, 0.05, 0.35, 4.0
theq = thtr + (thts - thtr) * (finf / vks) ** (1 / eps)
def model(ws, thti):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 730.0), nstp=(1, 73), tsmult=(1.0, 1.0))
    nc = 10
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=nc, delr=100.0, delc=100.0, top=100.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.30, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, nc - 1), 50.0)])
    pk = [(j, (0, 0, j), 1, -1, 0.5, vks, thtr, thts, thti, eps) for j in range(nc - 1)]
    pdat = [(j, finf, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) for j in range(nc - 1)]
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=nc - 1, ntrailwaves=15, nwavesets=60, packagedata=pk,
                            perioddata={0: pdat}, budget_filerecord="uzf.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    hd = gwf.output.head()
    h0 = hd.get_data(kstpkper=(0, 0))[0, 0, 0]
    ts = hd.get_ts((0, 0, 0))
    return h0, ts
for lab, th in (("THTI = equilibrium %.4f" % theq, theq), ("THTI = 0.08 (drier)", 0.08), ("THTI = 0.20 (wetter)", 0.20)):
    h0, ts = model("b11_%d" % int(th * 1e4), th)
    print(f"{lab:28s} h_ss={h0:8.4f}  h(t=100 d)={ts[np.argmin(abs(ts[:,0]-101))][1]:8.4f}  min over 2 yr={ts[1:,1].min():8.4f}  h(end)={ts[-1,1]:8.4f}")
