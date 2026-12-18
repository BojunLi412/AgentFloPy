# B10: LAK WEIR/MANNING outlets use g = 9.81 m/s^2 unless LENGTH_CONVERSION/TIME_CONVERSION are set;
#      model units (feet, days) are ignored.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, opts):
    sim, gwf = newsim(ws)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=2, nrow=3, ncol=3, delr=1000.0, delc=1000.0, top=100.0, botm=[50.0, 0.0],
                            idomain=[[[1,1,1],[1,0,1],[1,1,1]], np.ones((3,3), int)])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1e-6)
    flopy.mf6.ModflowGwfic(gwf, strt=60.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, 0), 60.0)])
    q_in = 20.0 * 86400.0  # 20 cfs into the lake
    flopy.mf6.ModflowGwflak(gwf, nlakes=1, noutlets=1, packagedata=[(0, 60.0, 1)],
        connectiondata=[(0, 0, (1, 1, 1), "vertical", 1e-9, 0.0, 0.0, 0.0, 0.0)],
        outlets=[(0, 0, -1, "weir", 55.0, 30.0, 0.0, 0.0)],
        perioddata=[(0, "inflow", q_in)], observations={"lak.csv": [("s", "stage", 1)]}, **opts)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds")
    run(sim)
    return np.genfromtxt(os.path.join(ws, "lak.csv"), delimiter=",", names=True)["S"].item()
# MF6 weir: Q = 2/3 * Cd * w * h * sqrt(2 g h), Cd = 0.61 (DCD)
Cd = 0.61; g = 9.80665*3.28081  # ft/s2
h = (20.0 / (2/3*Cd*30.0*np.sqrt(2*g)))**(2/3)
print("hand stage (ft-s units): %.4f" % (55.0 + h))
for k, o in {"no conversion": {}, "time_conversion only": {"time_conversion": 86400.0},
             "length+time conversion": {"length_conversion": 3.28081, "time_conversion": 86400.0}}.items():
    print(f"{k:25s} stage = {model('b10_'+k.replace(' ','_').replace('+','_'), o):10.4f} ft")
