"""Minimal evidence (MF6 6.8.1): interpolation methods of a time-series file. Series: 0 at t=0, -100 at t=4, -200 at
t=10; five time steps of 2 days. The rate a WEL boundary receives in each step:
LINEAR = average of the linear interpolant over the step, STEPWISE = the earlier value held, LINEAREND = value at the
end of the step."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(method):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 5, 1.0)])
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=5, delr=100.0, delc=100.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-4, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 15.0)])
    wel = flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((0, 0, 4), "qts")]},
                                  observations={"w.csv": [("q", "WEL", (0, 0, 4))]})
    wel.ts.initialize(filename="m.wel.ts", timeseries=[(0.0, 0.0), (4.0, -100.0), (10.0, -200.0)],
                      time_series_namerecord="qts", interpolation_methodrecord=method)
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    return np.loadtxt(ws / "w.csv", delimiter=",", skiprows=1)[:, 1]


for m in ("LINEAR", "STEPWISE", "LINEAREND"):
    print(f"{m:10s}", np.round(run(m), 2))
