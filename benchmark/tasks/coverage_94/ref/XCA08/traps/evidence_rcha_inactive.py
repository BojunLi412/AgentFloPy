"""Minimal evidence (MF6 6.8.1): array-based recharge (RCHA) without IRCH is assigned to layer 1. Where the layer-1
cell has IDOMAIN 0 the recharge is dropped without any message (it is not passed down to the active cell below).
Two layers, 1 x 20 cells of 10 m x 10 m, recharge 0.001 m/d everywhere (2.0 m3/d in total, 1.8 m3/d outside the two
constant-head cells); layer 1 inactive in 10 columns."""
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(irch):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    idomain = np.ones((2, 1, 20), dtype=int)
    idomain[0, 0, 5:15] = 0
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=20, delr=10.0, delc=10.0, top=20.0, botm=[10.0, 0.0], idomain=idomain)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, 0), 15.0), ((1, 0, 19), 15.0)])
    kw = {}
    if irch:
        kw["irch"] = np.where(idomain[0] == 1, 0, 1)        # zero-based for flopy: layer 1 where active, else layer 2
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.001, **kw)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="m.cbc", saverecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout
    q = flopy.utils.CellBudgetFile(ws / "m.cbc", precision="double").get_data(text="RCH")[0]["q"].sum()
    lst = (ws / "m.lst").read_text().upper()
    return float(q), ("WARNING" in lst)


for irch in (False, True):
    q, warn = run(irch)
    print(f"IRCH given: {str(irch):5s}  recharge that enters the model: {q:.3f} m3/d of 2.0 applied   warning in listing: {warn}")
