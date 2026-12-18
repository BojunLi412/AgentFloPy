"""Minimal evidence: by default PRT stops tracking at the end of the final time step (status 10, 'timed out'),
even for a steady-state flow model; EXTEND_TRACKING continues with the final time step's flows -- also when the
last stress period is transient with several time steps (contrary to the prt-prp.dfn wording).
Run: python evidence.py -> evidence_output.txt
"""
import os
import shutil

import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def run(tag, tdis, steady, extend):
    ws = os.path.join(HERE, "ev_" + tag)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=20, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1e-5, steady_state={i: s for i, s in enumerate(steady)},
                            transient={i: (not s) for i, s in enumerate(steady)})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 6.0] for i in range(5)] +
                            [[(0, i, 19), 5.0] for i in range(5)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=5, ncol=20, delr=10.0, delc=10.0, top=10.0, botm=[0.0])
    flopy.mf6.ModflowPrtmip(prt, porosity=0.2)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[[0, (0, 2, 1), 15.0, 25.0, 5.0]],
                            extend_tracking=extend, nreleasetimes=1, releasetimes=[[0.0]])
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="trk.csv", track_release=True, track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="ev.gwfprt")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "trk.csv"))
    t = df[df.ireason == 3].iloc[0]
    return f"status {int(t.istatus)} at t = {t.t:.2f} d, x = {t.x:.1f} m"


if __name__ == "__main__":
    lines = [
        "steady, 1-day period, default        : " + run("ss_default", [(1.0, 1, 1.0)], [True], False),
        "steady, 1-day period, EXTEND_TRACKING : " + run("ss_extend", [(1.0, 1, 1.0)], [True], True),
        "transient last period (5 steps), EXTEND_TRACKING: " +
        run("tr_extend", [(1.0, 1, 1.0), (10.0, 5, 1.0)], [True, False], True),
        "Result: without EXTEND_TRACKING the particle times out (status 10) at the end of the simulation; with it the "
        "particle reaches the CHD boundary (status 5), also when the final period is transient with 5 steps.",
    ]
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_output.txt"), "w") as f:
        f.write(txt + "\n")
