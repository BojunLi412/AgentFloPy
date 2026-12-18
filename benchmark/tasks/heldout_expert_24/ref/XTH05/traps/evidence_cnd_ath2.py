"""Minimal MF6 evidence: in GWE CND (as in GWT DSP) the vertical spreading of heat under horizontal flow is
controlled by ATH2, not ATV.

x-z section, 20 layers x 60 columns, uniform horizontal flow, constant-temperature cell (CTP 40 C) at the top-left,
ambient 10 C; tiny conductivities so that mechanical dispersion dominates.
  ath1_only  ALH=5, ATH1=0.5                  (ATH2 -> ATH1, ATV -> ATH2)
  atv        ALH=5, ATH1=0.5, ATV=0.005       -> identical to ath1_only
  ath2       ALH=5, ATH1=0.5, ATH2=0.005      -> thin plume
Source: src/Model/GroundWaterEnergy/gwe-cnd.f90 (calcdispellipse; ATH2/ATV defaults as in gwt-dsp.f90).
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(case, ws):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9)
    nl, nc = 20, 60
    dis = dict(nlay=nl, nrow=1, ncol=nc, delr=5., delc=5., top=20., botm=list(np.arange(19, -1, -1.0)))
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.)
    chd = [((k, 0, 0), 11.0, 10.0) for k in range(nl)] + [((k, 0, nc - 1), 10.0, 10.0) for k in range(nl)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD-1")
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8,
                               inner_dvclose=1e-9)
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweest(gwe, porosity=0.3, heat_capacity_solid=840.0, density_solid=2650.0)
    kw = dict(alh=5.0, ath1=0.5, ktw=1e-6, kts=1e-6)
    if case == "atv":
        kw["atv"] = 0.005
    if case == "ath2":
        kw["ath2"] = 0.005
    flopy.mf6.ModflowGwecnd(gwe, **kw)
    flopy.mf6.ModflowGweadv(gwe, scheme="upstream")
    flopy.mf6.ModflowGweic(gwe, strt=10.0)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, 0, 2), 40.0)])
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD-1", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return gwe.output.temperature().get_data()[:, 0, :]


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_cnd")
    for case in ["ath1_only", "atv", "ath2"]:
        t = run(case, os.path.join(base, case))
        print(f"{case:10s} column 31, layers 1,3,5,8 (C): {t[0, 30]:7.3f} {t[2, 30]:7.3f} {t[4, 30]:7.3f} {t[7, 30]:7.3f}")
