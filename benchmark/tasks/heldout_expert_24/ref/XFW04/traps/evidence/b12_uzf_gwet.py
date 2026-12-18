# B12: UZF SIMULATE_ET without LINEAR_GWET or SQUARE_GWET removes ET only from the unsaturated
#      zone; a water table inside the extinction depth loses nothing to ET.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _mf6 import *
import numpy as np, flopy
def model(ws, opts):
    sim, gwf = newsim(ws, nper=1, perlen=(100.0,), nstp=(20,), tsmult=(1.0,))
    nc = 10
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=nc, delr=100.0, delc=100.0, top=10.0, botm=[-20.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=9.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.3, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 9.0)])
    pk = [(j, (0, 0, j), 1, -1, 0.5, 0.5, 0.05, 0.35, 0.1, 4.0) for j in range(1, nc)]
    pk = [(i,) + p[1:] for i, p in enumerate(pk)]
    pdat = [(i, 0.0005, 0.004, 2.0, 0.06, 0.0, 0.0, 0.0) for i in range(nc - 1)]
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=nc - 1, ntrailwaves=7, nwavesets=40, packagedata=pk,
                            perioddata={0: pdat}, simulate_et=True, **opts)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", budget_filerecord="m.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    run(sim)
    cbc = gwf.output.budget()
    names = [n.decode().strip() for n in cbc.get_unique_record_names()]
    get = lambda t: cbc.get_data(text=t)[-1]["q"].sum() if t in names else 0.0
    return gwf.output.head().get_data()[0, 0, -1], get("UZF-GWET"), get("UZF-GWRCH"), get("CHD")
for k, o in {"SIMULATE_ET only": {}, "SIMULATE_ET + LINEAR_GWET": {"linear_gwet": True}, "SIMULATE_ET + SQUARE_GWET": {"square_gwet": True}}.items():
    h, et, rch, chd = model("b12_" + str(len(o) and list(o)[0]), o)
    print(f"{k:28s} head far end {h:8.4f}  GW-ET {et:9.3f}  GWRCH {rch:9.3f}  CHD {chd:9.3f}")
