"""Minimal evidence: PRP PERIOD-block release settings fill forward to later stress periods (like stress
packages), although prt-prp.dfn states the PERIOD block 'applies only to that stress period'.
Model: 1 layer, 5 x 20 cells, uniform flow; 3 stress periods (100 d, 1 step), (100 d, 4 steps), (100 d, 2 steps);
one release point.  We list the release times written to the track file for several schedules.
Run: python evidence.py -> evidence_output.txt
"""
import os
import shutil

import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
TDIS = [(100.0, 1, 1.0), (100.0, 4, 1.0), (100.0, 2, 1.0)]


def run(tag, **kw):
    ws = os.path.join(HERE, "ev_" + tag)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=TDIS)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=20, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 6.0] for i in range(5)] +
                            [[(0, i, 19), 5.0] for i in range(5)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=5, ncol=20, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowPrtmip(prt, porosity=0.2)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[[0, (0, 2, 1), 15.0, 25.0, 5.0]],
                            extend_tracking=True, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="trk.csv", track_release=True, track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="ev.gwfprt")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "trk.csv"))
    return sorted(df[df.ireason == 0].trelease.round(4).tolist())


if __name__ == "__main__":
    lines = ["Stress periods (perlen, nstp): " + str(TDIS)]
    for tag, kw in [("period1_FIRST", dict(perioddata={0: ["FIRST"]})),
                    ("period2_ALL", dict(perioddata={1: ["ALL"]})),
                    ("period2_LAST", dict(perioddata={1: ["LAST"]})),
                    ("releasetimes_0", dict(nreleasetimes=1, releasetimes=[[0.0]])),
                    ("no_schedule", dict())]:
        lines.append(f"{tag:16s} release times: {run(tag, **kw)}")
    lines.append("Result: 'FIRST' given only in period 1 releases at t=0, 100 and 200 (start of every period); "
                 "'ALL'/'LAST' given in period 2 also apply to period 3. Only RELEASETIMES (or no schedule) gives a "
                 "single release.")
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_output.txt"), "w") as f:
        f.write(txt + "\n")
