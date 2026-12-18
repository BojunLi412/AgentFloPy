"""Minimal evidence for the XPS05 mf6_behavior traps.
(1) GWF-GWF exchange between vertically offset cells: IHC = 1 uses the mean of the two cells' thicknesses as the
    connection thickness, IHC = 2 the vertical overlap.  Test: one west cell (top 10, bottom 0) connected to one
    east cell (top 2, bottom -8) -> overlap 2 m; compare the exchange flow with the analytical flow through a
    2-m window, Q = K * (2 m * width) * dh / (cl1 + cl2).
(2) GWT DSP: for horizontal flow the vertical spreading is ATH2 (default ATH1); ATV only acts on vertical flow.
Run: python evidence_ihc_and_ath2.py -> evidence_ihc_and_ath2.txt"""
import os
import shutil

import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def exchange(ihc):
    ws = os.path.join(HERE, f"ev_ihc{ihc}")
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    w = flopy.mf6.ModflowGwf(sim, modelname="w")
    e = flopy.mf6.ModflowGwf(sim, modelname="e")
    ims = flopy.mf6.ModflowIms(sim, pname="ims", outer_dvclose=1e-10, inner_dvclose=1e-12)
    sim.register_solution_package(ims, ["w", "e"])
    flopy.mf6.ModflowGwfdis(w, nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfdis(e, nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=2.0, botm=[-8.0], xorigin=10.0)
    for g, h in ((w, 1.0), (e, 0.0)):
        flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0)
        flopy.mf6.ModflowGwfic(g, strt=h)
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), h]])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="w", exgmnameb="e", nexg=1,
                            exchangedata=[[(0, 0, 0), (0, 0, 0), ihc, 5.0, 5.0, 10.0]],
                            observations={"x.csv": [("q", "flow-ja-face", 1)]})
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    return -float(pd.read_csv(os.path.join(ws, "x.csv")).Q.iloc[-1])


def dsp(**kw):
    ws = os.path.join(HERE, "ev_dsp_" + "_".join(f"{k}{v}" for k, v in kw.items()))
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="d", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(200.0, 100, 1.0)])
    g = flopy.mf6.ModflowGwf(sim, modelname="g")
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="g.ims")
    sim.register_solution_package(imsf, ["g"])
    nlay, ncol = 20, 60
    bot = [20.0 - (k + 1) for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(g, nlay=nlay, nrow=1, ncol=ncol, delr=2.0, delc=1.0, top=20.0, botm=bot)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(k, 0, 0), 10.6, 0.0] for k in range(nlay)] +
                            [[(k, 0, ncol - 1), 10.0, 0.0] for k in range(nlay)], auxiliary=["CONCENTRATION"],
                            pname="CHD")
    t = flopy.mf6.ModflowGwt(sim, modelname="t")
    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="t.ims", linear_acceleration="bicgstab")
    sim.register_solution_package(imst, ["t"])
    flopy.mf6.ModflowGwtdis(t, nlay=nlay, nrow=1, ncol=ncol, delr=2.0, delc=1.0, top=20.0, botm=bot)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3)
    flopy.mf6.ModflowGwtadv(t, scheme="tvd")
    flopy.mf6.ModflowGwtdsp(t, alh=2.0, ath1=0.2, **kw)
    flopy.mf6.ModflowGwtcnc(t, stress_period_data=[[(k, 0, 3), 100.0] for k in (2, 3)])
    flopy.mf6.ModflowGwtssm(t, sources=[("CHD", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="g", exgmnameb="t")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    c = flopy.utils.HeadFile(os.path.join(ws, "t.ucn"), text="CONCENTRATION").get_data()
    return float(c[12, 0, 33])


if __name__ == "__main__":
    qa = 10.0 * (2.0 * 10.0) * 1.0 / 10.0
    lines = [f"exchange flow IHC=1: {exchange(1):.4f}  IHC=2: {exchange(2):.4f}  analytical 2-m window: {qa:.4f} "
             f"(IHC=1 uses (10+10)/2 = 10 m)",
             f"conc 9 m below the source, 60 m downstream: ATH1=0.2 only {dsp():.3e}; ATH2=0.02 {dsp(ath2=0.02):.3e}; "
             f"ATV=0.02 {dsp(atv=0.02):.3e}",
             "Result: IHC=2 reproduces the overlap window, IHC=1 gives 5x the flow; ATV does not change vertical "
             "spreading of horizontal flow (ATH2 does)."]
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_ihc_and_ath2.txt"), "w") as f:
        f.write(txt + "\n")
