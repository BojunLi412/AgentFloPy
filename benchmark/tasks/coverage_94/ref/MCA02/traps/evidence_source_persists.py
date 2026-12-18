"""Minimal evidence (MF6 6.8.1): a mass source (GWT SRC) listed for stress period 1 only keeps loading in period 2;
an empty PERIOD 2 block is needed to stop it. 1-D column, no flow. Prints the mass in the model after each period."""
import subprocess
import sys
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(stop):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(2.0, 2, 1.0), (8.0, 8, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims")
    sim.register_ims_package(i1, ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=5, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0)])     # fixes the head; no flow anywhere
    flopy.mf6.ModflowGwfoc(gwf)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="c")
    i2 = flopy.mf6.ModflowIms(sim, filename="c.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(i2, ["c"])
    flopy.mf6.ModflowGwtdis(gwt, nrow=1, ncol=5, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    spd = {0: [((0, 0, 2), 100.0)]}
    if stop:
        spd[1] = []
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=spd)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="c.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="c")
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    u = flopy.utils.HeadFile(ws / "c.ucn", text="CONCENTRATION")
    return [float(u.get_data(kstpkper=k).sum() * 0.25) for k in u.get_kstpkper()]   # mass = sum(c) * porosity * 1 m3


a, b = run(stop=False), run(stop=True)
print("mass in the model at the end of period 1 and period 2 (source 100 per day for the 2 days of period 1):")
print("  SRC listed for period 1 only      :", np.round(a, 3), "-> the source ran for all 10 days")
print("  SRC period 1 + empty period 2 block:", np.round(b, 3), "-> the source stopped after 2 days")
assert abs(a[1] - 1000.0) < 1e-6 and abs(b[1] - 200.0) < 1e-6
