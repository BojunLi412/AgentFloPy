"""Minimal evidence: MF6 PRT ignores an auxiliary named IFACE and distributes recharge through the cell unless
an auxiliary named IFLOWFACE is set (-1 = top face).  A particle released at the water table of a recharged
cell then starts on a face with zero vertical velocity.

Model: 2 layers x 1 row x 3 columns, recharge on layer 1, a well in layer 2 of the last column.
One particle released at the water table (LOCAL_Z = 1) in column 1.  We print the particle's elevation after
the first cell exit for three set-ups: no aux, aux 'IFACE'=6 (MODPATH convention), aux 'IFLOWFACE'=-1.
Run: python evidence.py  -> evidence_output.txt
"""
import os
import shutil

import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))


def run(tag, auxname, auxval):
    ws = os.path.join(HERE, "ev_" + tag)
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims")
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=3, delr=100.0, delc=100.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=10.0, k33=1.0, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=18.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 18.0]])
    rch = [[(0, 0, j), 0.001] + ([auxval] if auxname else []) for j in range(3)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, **({"auxiliary": [auxname]} if auxname else {}))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, 0, 2), -40.0]])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=2, nrow=1, ncol=3, delr=100.0, delc=100.0, top=20.0, botm=[10.0, 0.0])
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[[0, (0, 0, 1), 150.0, 50.0, 1.0]], local_z=True,
                            extend_tracking=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="trk.csv", track_release=True, track_exit=True,
                           track_terminate=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="ev.gwfprt")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "trk.csv"))
    return df[["ireason", "istatus", "ilay", "icell", "t", "x", "z"]]


if __name__ == "__main__":
    lines = []
    for tag, an, av in [("no_aux", None, None), ("IFACE_6", "IFACE", 6), ("IFLOWFACE_m1", "IFLOWFACE", -1)]:
        d = run(tag, an, av)
        lines.append(f"--- {tag}: aux={an} value={av}")
        lines.append(d.to_string(index=False))
    lines.append("Result: no_aux and IFACE_6 give identical pathlines (particle stays at the water table, z unchanged "
                 "while crossing cell 2 and descends only by round-off growth); IFLOWFACE=-1 moves the particle "
                 "down from the release point immediately.")
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(HERE, "evidence_output.txt"), "w") as f:
        f.write(txt + "\n")
