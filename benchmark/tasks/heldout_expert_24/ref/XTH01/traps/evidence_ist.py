"""Minimal MF6 evidence for the MST/IST behaviours used by XTH01 traps T1-T4.

A: 1-D column (50 cells, 1 m), constant injection of 100 mg/L, breakthrough at cell 25.
   A1  MST porosity 0.18, no IST
   A2  MST porosity 0.18 + IST with VOLFRAC 0.35 and ZETAIM 0 (an inert immobile domain that exchanges nothing)
   A3  MST porosity 0.18*0.65 = 0.117, no IST
   -> A2 == A3 != A1: adding an IST package multiplies the MST porosity by (1 - sum VOLFRAC), i.e. MST porosity is
      per mobile-domain volume (src/Model/GroundWaterTransport/gwt-mst.f90: addto_volfracim, get_volfracm).
   A4  as A2 but with linear sorption (rho_b 1.9, Kd 0.12) -> sorbed capacity scales with (1-VOLFRAC)*rho_b too
   A5  as A4 but MST porosity 0.117/0.65... (same as A3 + sorption with rho_b*(1-VOLFRAC)) -> equals A4
B: single cell, no flow, IC = 100 mg/L.
   B1  IST with ZETAIM 0.01 and CIM given = 100   -> mobile stays 100
   B2  IST with ZETAIM 0.01 and CIM not given     -> mobile drops (immobile domain starts at 0; IC does not set it)
C: 1-D column, MST with BULK_DENSITY/DISTCOEF but no SORPTION keyword -> identical to no sorption (warning only).
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def column(ws, mst, ist=None, nc=50, tend=200.0):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10)
    dis = dict(nlay=1, nrow=1, ncol=nc, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), 0.1, 100.0)], auxiliary=["CONC"], pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, nc - 1), 1.0)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-9,
                               inner_dvclose=1e-10)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtmst(gwt, **mst)
    if ist is not None:
        flopy.mf6.ModflowGwtist(gwt, **ist)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONC")])
    flopy.mf6.ModflowUtlobs(gwt, continuous={"o.csv": [("c25", "CONCENTRATION", (0, 0, 24))]})
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    d = np.genfromtxt(os.path.join(ws, "o.csv"), delimiter=",", names=True)
    nwarn = sum("WARNING" in ln.upper() for ln in open(os.path.join(ws, "gwt.lst")))
    return d["C25"], nwarn


def batch(ws, give_cim):
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 10, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=1, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.28)
    kw = dict(porosity=0.43, volfrac=0.35, zetaim=0.01)
    if give_cim:
        kw["cim"] = 100.0
    flopy.mf6.ModflowGwtist(gwt, **kw)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="b.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return float(gwt.output.concentration().get_data()[0, 0, 0])


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_ist")
    inert = dict(porosity=0.5, volfrac=0.35, zetaim=0.0)
    a1, _ = column(os.path.join(base, "A1"), dict(porosity=0.18))
    a2, _ = column(os.path.join(base, "A2"), dict(porosity=0.18), inert)
    a3, _ = column(os.path.join(base, "A3"), dict(porosity=0.18 * 0.65))
    srb = dict(sorption="linear", bulk_density=1.9, distcoef=0.12)
    a4, _ = column(os.path.join(base, "A4"), dict(porosity=0.18, **srb), dict(inert, **srb))
    a5, _ = column(os.path.join(base, "A5"), dict(porosity=0.18 * 0.65, sorption="linear", bulk_density=1.9 * 0.65,
                                                  distcoef=0.12))
    for name, c in (("A1 MST n=0.18", a1), ("A2 MST n=0.18 + inert IST f=0.35", a2), ("A3 MST n=0.117", a3),
                    ("A4 A2 + sorption", a4), ("A5 n=0.117, rho_b=1.235", a5)):
        print(f"{name:34s} C(cell 25) at t = 20, 40, 80, 160 d: " + " ".join(f"{c[i]:7.3f}" for i in (19, 39, 79, 159)))
    print("B1 IST CIM=100 given : mobile C after 100 d =", round(batch(os.path.join(base, "B1"), True), 3))
    print("B2 IST CIM not given : mobile C after 100 d =", round(batch(os.path.join(base, "B2"), False), 3))
    c1, w1 = column(os.path.join(base, "C1"), dict(porosity=0.18))
    c2, w2 = column(os.path.join(base, "C2"), dict(porosity=0.18, bulk_density=1.9, distcoef=0.12))
    c3, w3 = column(os.path.join(base, "C3"), dict(porosity=0.18, sorption="linear", bulk_density=1.9, distcoef=0.12))
    for name, c, w in (("C1 no sorption", c1, w1), ("C2 Kd given, no SORPTION kw", c2, w2), ("C3 SORPTION linear", c3, w3)):
        print(f"{name:34s} C(cell 25) at t = 20, 40, 80, 160 d: " + " ".join(f"{c[i]:7.3f}" for i in (19, 39, 79, 159))
              + f"   warnings in gwt.lst: {w}")
