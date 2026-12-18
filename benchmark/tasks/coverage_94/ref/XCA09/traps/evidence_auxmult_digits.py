"""Minimal evidence (MF6 6.8.1) for two options met in the delivered model.
(1) AUXMULTNAME in a stress package: the conductance column is multiplied by the named auxiliary column.
(2) DIGITS in an observation file: simulated values are written with that many significant digits.
One cell with a river boundary (stage 10 m, conductance column 1000, auxiliary 'leak' 0.05) and a well of 20 m3/d:
head = 10 - 20 / (effective conductance)."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(auxmult, digits):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-12, inner_dvclose=1e-12)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=1, delr=10.0, delc=10.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfriv(gwf, auxiliary=["leak"], auxmultname="leak" if auxmult else None,
                            stress_period_data=[((0, 0, 0), 10.0, 1000.0, 5.0, 0.05)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), -20.0)])
    kw = {"digits": digits} if digits else {}
    flopy.mf6.ModflowUtlobs(gwf, continuous={"o.csv": [("h", "HEAD", (0, 0, 0))]}, **kw)
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    return (ws / "o.csv").read_text().splitlines()[1].split(",")[1]


print("head written to the observation file (stage 10 m, well 20 m3/d):")
print("  no AUXMULTNAME, default digits :", run(False, None), " (conductance 1000 -> 9.98)")
print("  AUXMULTNAME leak, default digits:", run(True, None), " (conductance 1000 x 0.05 = 50 -> 9.6)")
print("  AUXMULTNAME leak, DIGITS 4      :", run(True, 4))
print("  no AUXMULTNAME, DIGITS 4        :", run(False, 4), " (9.98 exactly here; in general 4 significant digits)")
print("  no AUXMULTNAME, DIGITS 3        :", run(False, 3))
