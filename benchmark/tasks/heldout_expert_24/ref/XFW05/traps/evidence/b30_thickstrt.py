# B30: NPF ICELLTYPE < 0 means "confined, thickness = STRT - BOT" ONLY when the THICKSTRT option is given;
#      without THICKSTRT MF6 silently treats ICELLTYPE < 0 as convertible (ICELLTYPE = 1).
#      (MODFLOW-2005 LPF LAYTYP < 0 behaviour needs ICELLTYPE < 0 + THICKSTRT.)
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, icell, thickstrt):
    sim, gwf = newsim(ws)
    n = 21
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=50.0, delc=50.0, top=30.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icell, k=10.0, thickstrt=thickstrt)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)       # initial saturated thickness 20 of 30 ft
    chd = [((0, i, j), 20.0) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 10, 10), -800.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    return gwf.output.head().get_data()[0, 10, 10]
for lab, ic, ts in (("ICELLTYPE 0 (T = K x 30)", 0, False), ("ICELLTYPE 1 (convertible)", 1, False),
                    ("ICELLTYPE -1 without THICKSTRT", -1, False), ("ICELLTYPE -1 with THICKSTRT (T = K x 20)", -1, True)):
    print(f"{lab:42s} head at well cell {model('b30_%d_%d' % (ic + 1, ts), ic, ts):9.4f}")
