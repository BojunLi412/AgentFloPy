"""Minimal evidence for the exchange_setup trap of XSS13 (MF6 6.8.1): two coupled flow models, two transport models,
with and without a GWT-GWT exchange.

Two strips A and B (5 cells each, one layer), flow from A to B at 25 ft3/d, age simulated with a zero-order
production of 1 per day (porosity 0.25, cell pore volume 250 ft3, so every cell adds 10 days of age).
  with GWT-GWT     age rises along A and continues in B (last cell of B: about 100 d)
  without GWT-GWT  normal termination, no message; the water that enters B through the GWF-GWF exchange carries no
                   age (B starts again at 10 d). In A the exchange outflow removes water but no age: the budget of A
                   has no exchange term, and the age produced in A piles up in its last cell (storage), growing with
                   the simulated time."""
import sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

OUT = [__doc__, ""]
for tag, with_exg in (("with", True), ("without", False)):
    ws = C.scratch("XSS13", "ev_x" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0e7, 1, 1.0)])
    imf = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, filename="f.ims")
    imt = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, linear_acceleration="BICGSTAB", filename="t.ims")
    for n, x0, chd in (("a", 0.0, [[(0, 0, 0), 10.0]]), ("b", 50.0, [[(0, 0, 4), 0.0]])):
        g = flopy.mf6.ModflowGwf(sim, modelname=n)
        flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=0.0, xorigin=x0)
        flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=2.25)
        flopy.mf6.ModflowGwfic(g, strt=5.0)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
        t = flopy.mf6.ModflowGwt(sim, modelname="t" + n)
        flopy.mf6.ModflowGwtdis(t, nlay=1, nrow=1, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=0.0, xorigin=x0)
        flopy.mf6.ModflowGwtic(t, strt=0.0)
        flopy.mf6.ModflowGwtadv(t)
        flopy.mf6.ModflowGwtmst(t, porosity=0.25, zero_order_decay=True, decay=-1.0)
        flopy.mf6.ModflowGwtssm(t, sources=[[]])
        flopy.mf6.ModflowGwtoc(t, concentration_filerecord=f"t{n}.ucn", saverecord=[("CONCENTRATION", "LAST")], printrecord=[("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=n, exgmnameb="t" + n, filename=f"{n}.gwfgwt")
    sim.register_ims_package(imf, ["a", "b"]); sim.register_ims_package(imt, ["ta", "tb"])
    exd = [[(0, 0, 4), (0, 0, 0), 1, 5.0, 5.0, 10.0, 0.0]]
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="a", exgmnameb="b", nexg=1, exchangedata=exd, auxiliary=["ANGLDEGX"])
    if with_exg:   # ANGLDEGX is required even without dispersion: XT3D is on by default on the GWT-GWT exchange
        flopy.mf6.ModflowGwtgwt(sim, exgtype="GWT6-GWT6", exgmnamea="ta", exgmnameb="tb", gwfmodelname1="a", gwfmodelname2="b",
                                nexg=1, exchangedata=exd, auxiliary=["ANGLDEGX"])
    sim.write_simulation(silent=True)
    C.run_mf6(ws)
    ca = flopy.utils.HeadFile(str(ws / "ta.ucn"), text="CONCENTRATION").get_data()[0, 0]
    cb = flopy.utils.HeadFile(str(ws / "tb.ucn"), text="CONCENTRATION").get_data()[0, 0]
    la = (ws / "ta.lst").read_text(); la = la[la.rfind("MASS BUDGET FOR ENTIRE MODEL"):]
    terms = [" ".join(l.split()) for l in la.splitlines() if "=" in l and "TOTAL" not in l and "IN - OUT" not in l and "PERCENT" not in l]
    disc = [l.split("=")[-1].strip() for l in la.splitlines() if "PERCENT DISCREPANCY" in l][0]
    OUT.append(f"{tag} GWT-GWT: age in A {np.round(ca, 2).tolist()}  age in B {np.round(cb, 2).tolist()}")
    OUT.append(f"    budget of transport model A (cumulative = rate columns of the listing), discrepancy {disc} %:")
    OUT += ["        " + t for t in terms]
    C.clean_binaries(ws)
txt = "\n".join(OUT)
print(txt)
(Path(__file__).resolve().parent / "no_transport_exchange.txt").write_text(txt + "\n")
