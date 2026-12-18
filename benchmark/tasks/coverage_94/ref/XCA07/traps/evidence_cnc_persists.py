"""Minimal evidence (MF6 6.8.1): a constant-concentration boundary (GWT CNC) listed for stress period 1 stays active in
later stress periods until a PERIOD block ends it; an empty PERIOD block makes the cell an ordinary cell again.
1-D column with steady flow from left to right, CNC = 100 in the first cell during period 1 (50 days), period 2 = 200
days. Concentration in the source cell and 10 m downstream at the end."""
import subprocess
import tempfile
from pathlib import Path

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(end_source):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(50.0, 50, 1.0), (200.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims")
    sim.register_ims_package(i1, ["f"])
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=40, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.39), ((0, 0, 39), 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="c")
    i2 = flopy.mf6.ModflowIms(sim, filename="c.ims", linear_acceleration="BICGSTAB")
    sim.register_ims_package(i2, ["c"])
    flopy.mf6.ModflowGwtdis(gwt, nrow=1, ncol=40, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtdsp(gwt, alh=0.5, ath1=0.05)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.25)
    spd = {0: [((0, 0, 1), 100.0)]}
    if end_source:
        spd[1] = []
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=spd)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="c.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="c")
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    c = flopy.utils.HeadFile(ws / "c.ucn", text="CONCENTRATION").get_data()[0, 0]
    return float(c[1]), float(c[11])


a, b = run(False), run(True)
print("concentration at the end of period 2 (source 100 during period 1), source cell and 10 m downstream:")
print(f"  CNC listed for period 1 only         : {a[0]:8.3f} {a[1]:8.3f}  -> the source is still active")
print(f"  CNC period 1 + empty period 2 block  : {b[0]:8.3f} {b[1]:8.3f}  -> the source was ended and flushed out")
assert a[0] > 99.0 and b[0] < 1.0
