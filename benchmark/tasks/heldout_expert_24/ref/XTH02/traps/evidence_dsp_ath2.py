"""Minimal MF6 evidence: for horizontal flow, GWT DSP (and GWE CND) use ATH2 -- not ATV -- for spreading in z.

x-z section, 20 layers x 60 columns, uniform horizontal flow, CNC source at the top-left.
Cases:
  ath1_only  ALH=5, ATH1=0.5                  (ATH2 -> ATH1, ATV -> ATH2)
  atv        ALH=5, ATH1=0.5, ATV=0.005       (MT3D-style 'vertical transverse' put in ATV)
  ath2       ALH=5, ATH1=0.5, ATH2=0.005
  both       ALH=5, ATH1=0.5, ATH2=ATV=0.005
Result: 'atv' is identical to 'ath1_only' (ATV is only used for vertical flow); 'ath2' and 'both' are identical
and show the thin plume. Source: src/Model/GroundWaterTransport/gwt-dsp.f90 (source_griddata, calcdispellipse):
at2 = ath2*(1-(qz/q)^2) + atv*(qz/q)^2.
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(case, ws):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9)
    nl, nc = 20, 60
    dis = dict(nlay=nl, nrow=1, ncol=nc, delr=5., delc=5., top=20., botm=list(np.arange(19, -1, -1.0)))
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.)
    chd = [((k, 0, 0), 11.0, 0.0) for k in range(nl)] + [((k, 0, nc - 1), 10.0, 0.0) for k in range(nl)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONC"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8,
                               inner_dvclose=1e-9)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    kw = dict(alh=5.0, ath1=0.5)
    if case == "atv":
        kw["atv"] = 0.005
    if case == "ath2":
        kw["ath2"] = 0.005
    if case == "both":
        kw.update(ath2=0.005, atv=0.005)
    flopy.mf6.ModflowGwtdsp(gwt, **kw)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, 2), 100.0)])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONC")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return gwt.output.concentration().get_data()[:, 0, :]


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_dsp")
    for case in ["ath1_only", "atv", "ath2", "both"]:
        c = run(case, os.path.join(base, case))
        print(f"{case:10s} column 31, layers 1,3,5,8: {c[0, 30]:7.3f} {c[2, 30]:7.3f} {c[4, 30]:7.3f} {c[7, 30]:7.3f}")
