# B24: SFR cross-section table XFRACTION is a FRACTION of RWID (MF6 multiplies it by RWID); entering surveyed
#      stations in feet as XFRACTION makes the channel RWID times wider -> shallower flow, larger wetted perimeter.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
xs_ft = [(0.0, 4.6), (5.0, 2.9), (9.0, 1.4), (13.0, 0.4), (17.0, 0.0), (21.0, 0.3), (26.0, 1.5), (31.0, 3.1), (36.0, 4.7)]
def model(ws, mode):
    sim, gwf = newsim(ws)
    nr, d = 5, 250.0
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=1, nrow=1, ncol=nr, delr=d, delc=d, top=100.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=50.0)
    flopy.mf6.ModflowGwfic(gwf, strt=90.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 90.0) for j in range(nr)])
    rwid = 36.0
    tab = [(s / rwid, z) for s, z in xs_ft] if mode == "fraction" else xs_ft
    pk = [(r, (0, 0, r), d, rwid, 0.002, 95.0, 1.0, 1e-9, 0.04, 1 if r in (0, nr - 1) else 2, 1.0, 0) for r in range(nr)]
    cn = [[r] + ([r - 1] if r > 0 else []) + ([-(r + 1)] if r < nr - 1 else []) for r in range(nr)]
    sfr = flopy.mf6.ModflowGwfsfr(gwf, nreaches=nr, packagedata=pk, connectiondata=cn, length_conversion=3.28081,
                                  time_conversion=86400.0, crosssections=[(r, "xs.tab") for r in range(nr)],
                                  perioddata=[(0, "inflow", 15.0 * 86400.0)],
                                  observations={"sfr.csv": [("d", "depth", 3), ("w", "wet-width", 3), ("p", "wet-perimeter", 3)]})
    flopy.mf6.ModflowUtlsfrtab(sfr, filename="xs.tab", nrow=len(tab), ncol=2, table=tab)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds")
    run(sim)
    o = np.genfromtxt(os.path.join(ws, "sfr.csv"), delimiter=",", names=True)
    return float(o["D"]), float(o["W"]), float(o["P"])
for mode in ("fraction", "absolute"):
    dpt, w, p = model("b24_" + mode, mode)
    print(f"stations entered as {mode:9s}: depth {dpt:7.4f} ft  wetted top width {w:8.2f} ft  wetted perimeter {p:8.2f} ft  (15 cfs, surveyed channel 36 ft wide)")
