"""Minimal evidence (MF6 6.8.1): storage keywords of the STO PERIOD blocks persist. With STEADY-STATE in period 1 and
no TRANSIENT keyword later, period 2 is also solved as a steady state (no message). One confined cell between a
constant head (10 m) and a well: the transient head lags, the steady head does not."""
import subprocess
import tempfile
from pathlib import Path

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(kw):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=2, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-6, sy=0.2, **kw)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 10.0)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 1), 0.0)], 1: [((0, 0, 1), -10.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    h = flopy.utils.HeadFile(ws / "m.hds")
    return float(h.get_data(kstpkper=(0, 1))[0, 0, 1])


print("head in the pumped cell at the end of period 2 (steady value 9.5 m):")
print("  STEADY-STATE period 1, TRANSIENT period 2 :", round(run({"steady_state": {0: True}, "transient": {1: True}}), 4))
print("  STEADY-STATE period 1, nothing for period 2:", round(run({"steady_state": {0: True}}), 4), "-> still steady")
print("  no PERIOD block at all                     :", round(run({}), 4), "-> transient from the start")
