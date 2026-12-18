"""Minimal evidence (MF6 6.8.1): specific yield is used only where STO ICONVERT > 0. With ICONVERT 0 (what flopy writes
by default) SY is ignored without any message, whatever NPF ICELLTYPE says. One cell drained by a well for one day:
head decline = Q / (S * area)."""
import subprocess
import tempfile
from pathlib import Path

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(iconvert, icelltype):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=iconvert, ss=1e-5, sy=0.2, transient={0: True})
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), -0.002)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    lst = (ws / "m.lst").read_text().upper()
    return 10.0 - float(flopy.utils.HeadFile(ws / "m.hds").get_data()[0, 0, 0]), ("WARNING" in lst)


print("decline of the head after pumping 0.002 m3 from a 100 m2 cell (with SY 0.2: 0.0001 m; with SS 1e-5 x 10 m: 0.2 m):")
for ic, it in ((1, 0), (0, 0), (0, 1)):
    d, warn = run(ic, it)
    print(f"  ICONVERT {ic}, ICELLTYPE {it}: decline {d:8.5f} m   warning in listing: {warn}")
