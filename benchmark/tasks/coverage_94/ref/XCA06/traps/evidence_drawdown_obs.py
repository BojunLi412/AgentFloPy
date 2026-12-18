"""Minimal evidence (MF6 6.8.1): the GWF observation type DRAWDOWN is IC strt minus head. It is not the change from a
simulated pre-pumping state. Two cells, constant head 8 m at one end, starting head 10 m, steady state without
pumping (period 1) and with a well (period 2). True drawdown of the well cell = head(period 1) - head(period 2)."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp())
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-10)
gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=2, delr=10.0, delc=10.0, top=20.0, botm=0.0)
flopy.mf6.ModflowGwfic(gwf, strt=10.0)
flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 8.0)])
flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 1), 0.0)], 1: [((0, 0, 1), -10.0)]})
flopy.mf6.ModflowUtlobs(gwf, continuous={"o.csv": [("h", "HEAD", (0, 0, 1)), ("dd", "DRAWDOWN", (0, 0, 1))]})
sim.write_simulation(silent=True)
r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
a = np.loadtxt(ws / "o.csv", delimiter=",", skiprows=1)
print("period  head     DRAWDOWN observation")
for row in a:
    print(f"  {row[0]:.0f}    {row[1]:7.3f}  {row[2]:7.3f}")
print(f"true drawdown caused by the well: {a[0, 1] - a[1, 1]:.3f} m; MF6 DRAWDOWN in period 2: {a[1, 2]:.3f} m "
      f"(= strt 10 - head); already {a[0, 2]:.3f} m before any pumping")
