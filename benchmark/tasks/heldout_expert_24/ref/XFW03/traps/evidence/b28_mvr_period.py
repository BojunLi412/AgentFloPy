# B28: an MVR PERIOD block replaces ALL movers of the previous block (unlike SFR/LAK/MAW/UZF period
#      data, which are incremental). Adding a WEL->SFR mover in period 2 silently drops the LAK->SFR mover
#      unless it is listed again.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, mvr_spd):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 1.0), nstp=(1, 1), tsmult=(1, 1))
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=3, ncol=6, delr=100.0, delc=100.0, top=20.0, botm=[10.0, 0.0],
                            idomain=[[[1]*6, [1, 0, 1, 1, 1, 1], [1]*6], np.ones((3, 6), int)])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1e-6)
    flopy.mf6.ModflowGwfic(gwf, strt=12.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, 0), 12.0)])
    flopy.mf6.ModflowGwfwel(gwf, mover=True, stress_period_data=[((1, 2, 5), -50.0)])
    flopy.mf6.ModflowGwflak(gwf, mover=True, nlakes=1, noutlets=1, packagedata=[(0, 12.0, 1)],
        connectiondata=[(0, 0, (1, 1, 1), "vertical", 1e-9, 0, 0, 0, 0)],
        outlets=[(0, 0, -1, "specified", 10.0, 0.0, 0.0, 0.0)],
        perioddata=[(0, "inflow", 1000.0), (0, "rate", -400.0)])
    pk = [(r, (0, 1, 2 + r), 100.0, 5.0, 0.001, 15.0 - r * 0.1, 1.0, 1e-9, 0.03, 1 if r in (0, 3) else 2, 1.0, 0) for r in range(4)]
    cn = [[0, -1], [1, 0, -2], [2, 1, -3], [3, 2]]
    flopy.mf6.ModflowGwfsfr(gwf, mover=True, nreaches=4, packagedata=pk, connectiondata=cn,
        perioddata=[(0, "inflow", 0.0)], observations={"sfr.csv": [("q", "ext-outflow", 4)]},
        length_conversion=1.0, time_conversion=86400.0)
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=2, maxpackages=3, packages=[("LAK_0",), ("SFR_0",), ("WEL_0",)], perioddata=mvr_spd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds")
    run(sim)
    return np.genfromtxt(os.path.join(ws, "sfr.csv"), delimiter=",", names=True)["Q"]
lak = ("LAK_0", 0, "SFR_0", 0, "FACTOR", 1.0)
wel = ("WEL_0", 0, "SFR_0", 2, "FACTOR", 1.0)
print("P1 lake->creek; P2 block lists only the new well->creek mover:", model("b28_a", {0: [lak], 1: [wel]}))
print("P1 lake->creek; P2 block lists both movers:                   ", model("b28_b", {0: [lak], 1: [lak, wel]}))
