# B25: UZF cells defined only in layer 1 while the water table lies in layer 2.
#      Where does infiltration go? Compare with UZF cells in both layers linked by IVERTCON.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, two_layer_uzf, newton=False):
    sim, gwf = newsim(ws, nper=2, perlen=(1.0, 365.0), nstp=(1, 36), tsmult=(1, 1), newton=newton, complexity="complex")
    nc = 10
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=nc, delr=100.0, delc=100.0, top=100.0, botm=[60.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=2.0)
    flopy.mf6.ModflowGwfic(gwf, strt=40.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.30, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, nc - 1), 40.0)])
    finf, vks, thtr, thts, eps = 0.002, 0.5, 0.05, 0.35, 4.0
    theq = thtr + (thts - thtr) * (finf / vks) ** (1 / eps)
    pk, pd = [], []
    for j in range(nc - 1):
        if two_layer_uzf:
            i1 = len(pk); pk.append((i1, (0, 0, j), 1, i1 + 1, 0.5, vks, thtr, thts, theq, eps))
            i2 = len(pk); pk.append((i2, (1, 0, j), 0, -1, 0.5, vks, thtr, thts, theq, eps))
            pd.append((i1, finf, 0, 0, 0, 0, 0, 0))
        else:
            i1 = len(pk); pk.append((i1, (0, 0, j), 1, -1, 0.5, vks, thtr, thts, theq, eps))
            pd.append((i1, finf, 0, 0, 0, 0, 0, 0))
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=len(pk), ntrailwaves=7, nwavesets=40, packagedata=pk, perioddata={0: pd}, budget_filerecord='uzf.cbc')
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    hd = gwf.output.head()
    cbc = gwf.output.budget()
    rch = [cbc.get_data(kstpkper=k, text="UZF-GWRCH")[0]["q"].sum() for k in [(0, 0), (35, 1)]]
    return hd.get_data(kstpkper=(0, 0))[:, 0, 0], hd.get_data(kstpkper=(35, 1))[:, 0, 0], rch
for lab, kw in {"UZF layer 1 only (standard)": dict(two_layer_uzf=False), "UZF layer 1 only (newton)": dict(two_layer_uzf=False, newton=True),
                "UZF layers 1+2 with IVERTCON": dict(two_layer_uzf=True), "UZF layers 1+2 IVERTCON newton": dict(two_layer_uzf=True, newton=True)}.items():
    h0, h1, r = model("b25_" + lab.split()[1] + ("n" if kw.get("newton") else "") + str(kw["two_layer_uzf"]), **kw)
    print(f"{lab:32s} SS heads col1 {np.round(h0,3)}  end heads {np.round(h1,3)}  GWRCH SS/end {np.round(r,2)} (applied {0.002*1e4*9:.0f})")

for ws in ["b25_layerFalse", "b25_layersTrue"]:
    u = flopy.utils.CellBudgetFile(ws + "/uzf.cbc")
    for t in u.get_unique_record_names():
        for kk in [(0, 0), (35, 1)]:
            d = u.get_data(kstpkper=kk, text=t.decode())[0]
            print(ws, kk, t.decode().strip(), round(float(d["q"].sum()), 3))
