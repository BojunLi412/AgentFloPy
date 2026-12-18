# B27: HFB data are read per stress period; a PERIOD block for a later period REPLACES the barrier list
#      (barriers from earlier blocks are dropped). (MODFLOW-2005 HFB6 barriers were static.)
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, hfbspd):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 1.0), nstp=(1, 1), tsmult=(1, 1))
    n, d = 1, 100.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=3, ncol=10, delr=d, delc=d, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    chd = [((0, i, 0), 8.0) for i in range(3)] + [((0, i, 9), 2.0) for i in range(3)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfbspd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    hd = gwf.output.head()
    return [hd.get_data(kstpkper=(0, p))[0, 1, 3:7].round(3) for p in range(2)]
fault = [((0, i, 4), (0, i, 5), 0.001) for i in range(3)]   # fault between columns 5 and 6
wall = [((0, i, 2), (0, i, 3), 0.0001) for i in range(3)]   # new wall between columns 3 and 4 from period 2
print("P2 block lists only the new wall:   ", model("b27_a", {0: fault, 1: wall}))
print("P2 block lists fault + new wall:    ", model("b27_b", {0: fault, 1: fault + wall}))
