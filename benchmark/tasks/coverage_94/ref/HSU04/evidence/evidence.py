"""Minimal evidence for the two mf6_behavior traps of HSU04 (PRT).
A. Recharge without IFLOWFACE is a source distributed over the cell volume: a particle released exactly at the water
   table has zero vertical velocity and never sinks; with IFLOWFACE = -1 (top face) it sinks with the recharge.
B. PRT terminates particles at the end of the last time step (istatus 10) unless EXTEND_TRACKING is set.
Model: a strip of 20 cells x 2 layers, recharge on top, fixed head at one end of layer 2."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(iflowface, extend, perlen):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, linear_acceleration="BICGSTAB", filename="g.ims")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True, newtonoptions="NEWTON")
    sim.register_ims_package(ims, ["g"])
    kw = dict(nlay=2, nrow=1, ncol=20, delr=50.0, delc=50.0, top=30.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[10.0, 50.0], k33=[1.0, 5.0], save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((1, 0, 19), 20.0)])
    if iflowface:
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"], stress_period_data=[((0, 0, j), 0.001, -1) for j in range(20)])
    else:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, 0, j), 0.001) for j in range(20)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="g.hds", budget_filerecord="g.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="p")
    flopy.mf6.ModflowPrtdis(prt, **kw)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[(0, (0, 0, 5), 275.0, 25.0, 1.0)], perioddata={0: ["FIRST"]},
                            local_z=True, extend_tracking=extend or None, exit_solve_tolerance=1e-7)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="p.trk.csv", track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="g", exgmnameb="p")
    ems = flopy.mf6.ModflowEms(sim, filename="p.ems"); sim.register_solution_package(ems, ["p"])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    t = np.atleast_1d(np.genfromtxt(ws + "/p.trk.csv", delimiter=",", names=True))[-1]
    shutil.rmtree(ws, ignore_errors=True)
    return {"istatus": int(t["istatus"]), "layer": int(t["ilay"]), "x_m": float(t["x"]), "z_m": float(t["z"]), "t_years": float(t["t"] / 365.25)}


if __name__ == "__main__":
    out = {"A_distributed_recharge_extend": run(False, True, 1.0), "A_top_face_recharge_extend": run(True, True, 1.0),
           "B_top_face_no_extend_10yr_period": run(True, False, 3652.5),
           "reading": "A: without IFLOWFACE the particle released at the water table has no downward velocity; it stays at the top of "
                      "the flow system and needs 135 years to the outlet instead of 17 (top-face recharge), arriving at the very top "
                      "of layer 2. B: without EXTEND_TRACKING the same particle is stopped at the end of the 10-year period with "
                      "istatus 10."}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
