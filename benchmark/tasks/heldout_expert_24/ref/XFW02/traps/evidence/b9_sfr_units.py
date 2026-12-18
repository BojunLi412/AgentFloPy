# B9: SFR Manning equation assumes SI (m, s) unless LENGTH_CONVERSION/TIME_CONVERSION are given;
#     model LENGTH_UNITS (DIS) and TIME_UNITS (TDIS) are ignored.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, opts):
    sim, gwf = newsim(ws, time_units="days")
    nr = 10; d = 500.0
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=1, nrow=1, ncol=nr, delr=d, delc=d, top=100.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=95.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 95.0) for j in range(nr)])
    pk = []; cn = []
    for r in range(nr):
        pk.append((r, (0, 0, r), d, 20.0, 0.001, 96.0, 1.0, 1e-9, 0.035, 2 if 0 < r < nr-1 else 1, 1.0, 0))
        c = [r]
        if r > 0: c.append(r-1)
        if r < nr-1: c.append(-(r+1))
        cn.append(c)
    q = 10.0 * 86400.0  # 10 cfs in ft3/d
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=nr, packagedata=pk, connectiondata=cn,
        perioddata=[(0, "inflow", q)], observations={"sfr.csv": [("d5", "depth", 5)]}, **opts)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds")
    run(sim)
    return np.genfromtxt(os.path.join(ws, "sfr.csv"), delimiter=",", names=True)["D5"].item()
# Manning (US units): Q_cfs = 1.486/n * A * R^(2/3) * S^0.5, rectangular w=20 ft
from scipy.optimize import brentq
f = lambda dd: 1.486/0.035*20*dd*(20*dd/(20+0*dd))**(2/3)*0.001**0.5 - 10.0  # MF6 uses R = A / wetted perimeter (width only)
print("hand depth (wide-channel, P=width): %.4f ft" % brentq(f, 1e-4, 50))
for k, o in {"no conversion": {}, "time_conversion only": {"time_conversion": 86400.0},
             "length+time conversion": {"length_conversion": 3.28081, "time_conversion": 86400.0}}.items():
    print(f"{k:25s} depth = {model('b9_'+k.replace(' ','_').replace('+','_'), o):10.4f} ft")
