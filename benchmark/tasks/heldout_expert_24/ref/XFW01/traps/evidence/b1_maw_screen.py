# B1: MAW CONDEQN SPECIFIED/THIEM/SKIN/CUMULATIVE silently reset SCRN_TOP/SCRN_BOT to the top/bottom of the
#     connected cell (only MEAN honours them); no warning is written.  The CUMULATIVE (MNW2 SKIN) equation contains
#     the screen length in its skin term, but the reset makes it the full cell thickness.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, condeqn, scrn, hk=0.0, rs=0.0):
    sim, gwf = newsim(ws)
    n, d = 41, 20.0
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=0.0, botm=[-30.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    chd = [((0, i, j), 0.0) for i in range(n) for j in range(n) if i in (0, n-1) or j in (0, n-1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    c = n // 2
    flopy.mf6.ModflowGwfmaw(gwf, boundnames=True, print_input=True, head_filerecord="maw.hds",
        packagedata=[(0, 0.15, -30.0, 0.0, condeqn, 1, "pw")],
        connectiondata=[(0, 0, (0, c, c), scrn[0], scrn[1], hk, rs)],
        perioddata=[(0, "rate", -1000.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")])
    run(sim)
    hw = flopy.utils.HeadFile(os.path.join(ws, "maw.hds"), text="HEAD").get_data().ravel()[0]
    return hw, gwf.output.head().get_data()[0, c, c]
A = 400.0; r0 = np.sqrt(A / (8 * np.pi)); rw, rs, ks, K, b = 0.15, 0.5, 1.0, 10.0, 30.0
Cthiem_full = 2 * np.pi * K * b / np.log(r0 / rw)
C_cum = lambda L: 1.0 / (np.log(r0 / rs) / (2 * np.pi * K * b) + np.log(rs / rw) / (2 * np.pi * ks * L))
res = {
 "THIEM full screen (0,-30)": model("b1_thiem_full", "THIEM", (0.0, -30.0)),
 "THIEM partial screen (-10,-20)": model("b1_thiem_part", "THIEM", (-10.0, -20.0)),
 "SPECIFIED Thiem x 10/30 (intended)": model("b1_spec", "SPECIFIED", (-10.0, -20.0), hk=Cthiem_full * 10 / 30),
 "CUMULATIVE full screen": model("b1_cum_full", "CUMULATIVE", (0.0, -30.0), hk=ks, rs=rs),
 "CUMULATIVE partial screen (-10,-20)": model("b1_cum_part", "CUMULATIVE", (-10.0, -20.0), hk=ks, rs=rs),
 "SPECIFIED cumulative with L=10 (intended)": model("b1_cum_spec", "SPECIFIED", (-10.0, -20.0), hk=C_cum(10.0)),
 "MEAN partial screen (honours screen)": model("b1_mean", "MEAN", (-10.0, -20.0), hk=ks, rs=rs),
}
for k, v in res.items():
    print(f"{k:44s} well head {v[0]:9.4f}  cell head {v[1]:9.4f}")
print("THIEM/CUMULATIVE partial == full screen -> screen elevations ignored; listing (PRINT_INPUT) shows the reset screen")
