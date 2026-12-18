"""Minimal evidence (MF6 6.8.1): sign and meaning of SFR flow observations. Three reaches with 100 m3/d inflow and no
leakage (reaches not connected to cells via rhk = 0). DOWNSTREAM-FLOW and EXT-OUTFLOW are written negative; OUTFLOW of
the last reach is 0 (its water leaves as EXT-OUTFLOW)."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp())
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim)
gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=3, delr=100.0, delc=100.0, top=10.0, botm=0.0)
flopy.mf6.ModflowGwfic(gwf, strt=5.0)
flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 5.0)])
pk = [(i, (0, 0, i), 100.0, 2.0, 0.001, 8.0 - 0.1 * i, 0.5, 0.0, 0.03, 1 if i in (0, 2) else 2, 1.0, 0) for i in range(3)]
cd = [[0, -1], [1, 0, -2], [2, 1]]
obs = {"sfr.csv": [("ds1", "DOWNSTREAM-FLOW", 1), ("us2", "UPSTREAM-FLOW", 2), ("out2", "OUTFLOW", 2),
                   ("ds3", "DOWNSTREAM-FLOW", 3), ("out3", "OUTFLOW", 3), ("ext3", "EXT-OUTFLOW", 3)]}
flopy.mf6.ModflowGwfsfr(gwf, nreaches=3, packagedata=pk, connectiondata=cd, time_conversion=86400.0,
                        perioddata={0: [(0, "INFLOW", 100.0)]}, observations=obs)
sim.write_simulation(silent=True)
r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
names = open(ws / "sfr.csv").readline().strip().split(",")
vals = np.loadtxt(ws / "sfr.csv", delimiter=",", skiprows=1)
for n, v in zip(names[1:], vals[1:]):
    print(f"  {n:5s} {v:10.3f}")
