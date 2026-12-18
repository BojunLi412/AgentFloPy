"""Minimal MF6 evidence: MST DECAY / DECAY_SORBED / BULK_DENSITY / DISTCOEF arrays are silently ignored unless the
FIRST_ORDER_DECAY (or ZERO_ORDER_DECAY) and SORPTION keywords are given (MF6 only writes a warning to the listing).

1-D column, constant injection of 100 mg/L; breakthrough at cell 25 and the listing warnings.
  A  no decay
  B  DECAY = 0.01/d given, no FIRST_ORDER_DECAY keyword        -> identical to A
  C  DECAY = 0.01/d with FIRST_ORDER_DECAY                      -> attenuated
  D  BULK_DENSITY/DISTCOEF given, no SORPTION keyword            -> identical to A
Source: src/Model/GroundWaterTransport/gwt-mst.f90 (source_data: store_warning, not store_error).
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def column(ws, mst):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(200.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10)
    dis = dict(nlay=1, nrow=1, ncol=50, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), 0.1, 100.0)], auxiliary=["CONC"], pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 49), 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-9,
                               inner_dvclose=1e-10)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtmst(gwt, **mst)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONC")])
    flopy.mf6.ModflowUtlobs(gwt, continuous={"o.csv": [("c25", "CONCENTRATION", (0, 0, 24))]})
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = np.genfromtxt(os.path.join(ws, "o.csv"), delimiter=",", names=True)["C25"]
    warn = [ln.strip() for ln in open(os.path.join(ws, "gwt.lst")) if ln.strip().startswith("WARNING")]
    return c, warn


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_mst")
    cases = {"A no decay": dict(porosity=0.3),
             "B DECAY, no keyword": dict(porosity=0.3, decay=0.01),
             "C DECAY + FIRST_ORDER_DECAY": dict(porosity=0.3, decay=0.01, first_order_decay=True),
             "D Kd, no SORPTION keyword": dict(porosity=0.3, bulk_density=1.8, distcoef=0.2)}
    for i, (name, kw) in enumerate(cases.items()):
        c, w = column(os.path.join(base, f"c{i}"), kw)
        print(f"{name:30s} C(cell 25) t=40,80,160 d: {c[39]:8.3f} {c[79]:8.3f} {c[159]:8.3f}   listing warnings: {w[:1]}")
